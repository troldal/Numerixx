# A walkthrough of `include/numerixx/deriv.hpp`

Status: describes `deriv.hpp` as of 5f84e14 and `math.hpp` as of cdf3214 (refreshed 2026-12-12). Later changes:
`git log 5f84e14..HEAD -- include/numerixx/deriv.hpp include/numerixx/math.hpp`. Section 9, and the passages of
Parts I and II on Ridders' engine, are written against `deriv.hpp` as of 8f995f0 (Phase 10.2), and their line
numbers are those of that header.

## How to read this document

This document explains the header from the top down, in three parts.

- **Part I, the shape.** It describes what the header offers, the two ideas behind its six methods, the layers of
  the code, and how a call travels through them. It shows almost no code.
- **Part II, the parts and their contracts.** It takes each component in the order in which a call meets it, and
  says what the component is for, what it needs, what it gives, how it fails and what calls it. It shows the
  signatures but not the bodies, and it states, once, the four rules that shape almost every line of the header.
- **Part III, how the parts work.** It shows the code of every function and explains it line by line. Part III
  still has its earlier order (sections A, B and 0 to 14), and it is to be reordered so that it follows the call
  path as well.

Parts I and II each end with questions, and the answers follow the questions. Read the part, answer the questions
without looking back, and then check your answers: a question you could not answer tells you which section to read
again.

The mathematics behind the methods, that is Taylor series, truncation against rounding, the choice of step and
Richardson extrapolation, is in the book, and Part I gives only as much of it as you need to follow the code. Line
numbers refer to `deriv.hpp`, unless `math.hpp` is named.

---

# Part I. The shape

## I.1 What the header offers

The header offers three functions, which use a small vocabulary of types:

```cpp
namespace dv = nxx::deriv;
auto const r = dv::derivative(fn, x);                          // f' by Central<2>, with the default step
auto const r3 = dv::derivative<dv::Central<4>, 3>(fn, x, h);   // f''' by Central<4>, with the step h
auto const rr = dv::derivative<dv::Ridders>(fn, x);            // f' by Ridders, with an error estimate
double const h0 = dv::default_step<dv::Ridders>(x);            // the step derivative<Ridders>(fn, x) starts from
auto const d = dv::derivative_of<dv::Ridders>(fn);             // d(x) is derivative<Ridders>(fn, x)
```

- **`derivative<M, N>(fn, x [, h])`** estimates the N-th derivative of `fn` at `x` by the method `M`, for N from 1
  to 4. It returns a `std::expected<Estimate<T>, error>`, which holds either an `Estimate` or an `error`. The
  `Estimate` holds the value, and for the three Ridders methods also an estimate of its error.
- **`default_step<M, N>(x)`** returns the step that `derivative` uses when you pass none.
- **`derivative_of<M, N>(fn)`** packages the same derivative as a callable, for an algorithm that takes the
  derivative as a function, such as Newton's method in `nxx::roots`.

The vocabulary consists of `error`, which has a single value, `non_finite`; `Estimate<T>`; `order`, whose values
`first` to `fourth` name the orders 1 to 4; and six method tags. A method is a *type*, and it is chosen at compile
time. There is therefore no run-time switch on the method, and every combination of method, order and real type
compiles to a separate function.

## I.2 The two ideas behind the six methods

**A stencil** estimates f^(N)(x) from the values of `fn` at a few points x + k h, where the *nodes* k are small
integers:

    f^(N)(x) ~= sum_k c_k fn(x + k h) / (D h^N)

The numerators c_k and the denominator D are integers. For f', `Central<2>` has the nodes -1 and 1, the numerators -1
and 1 and the denominator 2, which gives (fn(x + h) - fn(x - h)) / 2h. The nodes fix the weights, so the header computes
the weights at compile time from the nodes and keeps them in a `Table`. The error of a stencil has two parts. The
truncation error, about h^P for a rule of accuracy order P, shrinks as h shrinks, while the rounding error, about eps
|f| / h^N, grows as h shrinks, and the default step is chosen to balance the two. A stencil makes one pass over its
points, P + N - 1 of them for a central rule and P + N for a one-sided rule. It gives no error estimate, because it
computes a single number and has nothing to compare it with. There are three families of stencils: `Central<P>` samples
both sides of x, `Forward<P>` samples x and the points above it, and `Backward<P>` samples x and the points below it.

**Ridders' method** evaluates one simple stencil, which is called its *base*, at the steps h, h/2, h/4, and so on,
and it combines the results in Richardson's tableau. The error of the base is a series in h whose powers are known:
`Central<2>` has only the even powers, and `Forward<1>` has every power. Because the powers are known, two
neighbouring levels can be combined so that the leading term of the error cancels, and each further column of the
tableau removes one more term:

```
step       level   column 1   column 2
h          D_0
h/2        D_1     A[1][1]
h/4        D_2     A[2][1]    A[2][2]
h/8        D_3     A[3][1]    A[3][2]   ...
           A[i][j] = A[i][j-1] + (A[i][j-1] - A[i-1][j-1]) / (r - 1),   r = 4^j (central) or 2^j (one-sided)
```

The tableau holds many estimates of the same derivative, so the change of an entry from its parent estimates the entry's
error, and the method keeps the entry whose estimate is smallest. It stops when an entry equals its parent, when h
reaches the resolution of x, or when two levels in a row improve nothing, which means that rounding has taken over. It
starts a new tableau at smaller steps when `fn` is not finite at one of the points it sampled, and also when the result
looks untrusted, for example because of a pole close to x. `Ridders` uses the base `Central<2>` and `ForwardRidders` the
base `Forward<1>`, while `BackwardRidders` applies `ForwardRidders` to the function fn(-t) at the point -x.

## I.3 The layers

A call passes through three layers, and two more layers underneath serve all of them:

```
PUBLIC         derivative<M,N>(fn, x)    derivative<M,N>(fn, x, h)    derivative_of<M,N>(fn)    default_step<M,N>(x)
               (+ deprecated twins)       (+ deprecated twin)          -> DerivativeOf, d(x)
                    |                          |                            |
DISPATCH       derivative_default  <-----------|----------------------------+
               checks x, h = default_step      |
                    |                          |
                    +------> derivative_with_step: checks h and x, chooses the engine by M
                                    |
               +--------------------+-----------------------+---------------------------------+
               | stencil            | Ridders, ForwardRidders                                  | BackwardRidders
ENGINES        stencil_derivative   ridders<Central<2> or Forward<1>, N>          ridders<Forward<1>, N> on
               (one pass)           (adaptive loop; one ridders_level per step)    Mirrored fn(-t), at -x
                    |                          |
BUILDING       difference, second_difference, weighted_sum: call fn at the points, check every value, form
BLOCKS         the difference or sum, and return what the rounding estimate needs

UNDERNEATH     weight tables (make_table, built at compile time)    steps (scale, stencil_step, the divisors)
               overflow-safe arithmetic (fits, sum_fits, saturating_*)    math.hpp (real, callable, abs, isfinite)
```

- **The public layer** decides at compile time whether a call is allowed, that is whether the method and the order
  are valid, whether `fn` is suitable, and whether `T` holds the method's weights exactly. It also decides whether
  the call warns, as it does for a derivative above the first in `float`. Each of its function bodies is a single
  line.
- **The dispatch layer** validates the run-time inputs `x` and `h` once, supplies the default step when you pass
  none, and chooses the engine with `if constexpr`.
- **The engines** compute the derivative. `stencil_derivative` does so in one pass, while `ridders` runs an adaptive
  loop over an explicit state, whose action `advance` tries one level at a time and calls `ridders_level` for the
  value of the base rule at each step.
- **The building blocks** are the functions that call `fn`. Each of them checks every value before it uses it, and
  returns, beside its result, the values and spacings from which the rounding estimate is computed.
- **Underneath** lie the weight tables, the default steps, and arithmetic that never lets an overflow pass
  unnoticed.

## I.4 What is decided when

| At compile time                                    | At run time (or in a constant evaluation)       |
|----------------------------------------------------|-------------------------------------------------|
| whether M is a method and N an order from 1 to 4   | whether x and h are finite, and h positive      |
| whether fn takes a T and returns a T               | the values of fn                                |
| M's weight table for N; whether T holds it exactly | whether a point, sum or quotient would overflow |
| whether the call warns (order > 1, coarse T)       | the step, when none is passed                   |
| which engine runs; which base rule a level uses    | Ridders' levels, its stopping and its restarts  |

Every function is `constexpr`, and the functions that build the tables are `consteval`. The work in the right-hand
column can therefore also run at compile time, so that a `static_assert` can compute a derivative.

## I.5 How failures travel

Every failure is reported as the same error, `error::non_finite`. It covers a non-finite `x`; a step that is not
positive and finite; `fn` returning infinity or NaN; a point, sum or quotient that would overflow; and a step below
the resolution of `x`. Each of these is detected *before* the arithmetic that would produce it, and the error is
returned as `std::unexpected(error::non_finite)`, unchanged, up through the layers. Nothing in the header throws,
but an exception that `fn` or `T` throws passes through to you.

The `Estimate` of a stencil has no `abs_error`. The `Estimate` of Ridders' method has one, which is an estimate of
the error and not a bound on it. Ridders' method does not fail when a tableau goes wrong, because it restarts
instead: it fails only when fn(x) is needed and is not finite, or when no tableau reaches two finite levels.

## I.6 Four rules behind almost every line

Part II.9 states these rules in full, and Part III shows them at work in the code.

1. **Everything can run at compile time.** A constant evaluation turns arithmetic that overflows or produces a NaN
   into a compile error. The code therefore checks before it computes, and a failure becomes an error value even
   inside a `static_assert`.
2. **T is any real type**, including a Boost.Multiprecision type with expression templates. Constants are therefore
   written `T(2)`, never `2.0`; intermediate values are declared `T const`, never `auto`; and calls into the
   library are qualified with their namespace.
3. **No overflow is ever formed.** Where an overflow would mean failure, a predicate such as `fits` or `sum_fits`
   checks the operation before it is carried out. Where an overflow would only mean "very large", as in an error
   estimate, the operation saturates at the largest value of the type.
4. **Rounding is accounted for** in Ridders' method. Each level carries a *floor*, which is the rounding error of
   its value, and no error estimate is allowed to fall below the floor.

## I.7 Check yourself

1. List the functions that a call `derivative<Central<4>>(fn, x)` passes through, in order, and say what each of
   them checks.
2. Which engine and which base rule does `derivative<BackwardRidders, 3>(fn, x)` reach? At which points does `fn`
   receive its arguments, and what happens to the sign of the result?
3. For `derivative<Ridders, 2>(fn, 1.0f)`, name four things that are decided at compile time.
4. Why does a stencil return no error estimate, while Ridders' method does?
5. Name three different causes of `error::non_finite`. Why is each of them detected before the arithmetic it
   guards?
6. Ridders' method receives a NaN from `fn` at its first step. Does the call fail, and if not, what does the method
   do?

### Answers

1. On its main path, the call passes through these functions, in order. `derivative` checks only its compile-time
   constraints. `derivative_default` checks that x is finite and computes `default_step<Central<4>, 1>(x)`.
   `derivative_with_step` checks h, checks x again, and chooses the stencil engine. `stencil_derivative<Central<4>, 1>`
   checks that the points and the divisor fit, that the points differ from each other, and, through `weighted_sum`,
   every value and every sum.
2. It reaches `ridders<Forward<1>, 3>`, which runs on `Mirrored`, the function t -> fn(-t), at the point -x. `fn`
   therefore receives x and the points x - h_i, x - 2 h_i and x - 3 h_i, and never a point above x. A derivative of
   odd order of fn(-t) has the opposite sign to that of fn, so the value is negated.
3. It is decided at compile time that `Ridders` is a method and 2 a valid order; that `fn` can be called with a
   `float` and returns one; what the weight table of the base `Central<2>` for f'' is, and that `float` holds it
   exactly; that the order is above 1 in a coarse type, which selects the deprecated twin and its warning; and that
   the engine is `ridders<Central<2>, 2>`, whose levels take the branch of the second difference.
4. A stencil computes one number at one step, so it has nothing to compare that number with. Ridders' tableau holds
   many estimates of the same derivative, and the differences between them measure the error.
5. A NaN `x`, a step `h = 0`, `fn` returning infinity, a sum of terms beyond the largest value, and `x + h == x` are
   all examples. Each is detected first because a constant evaluation turns arithmetic that produces a NaN or
   overflows into a compile error (rule 1), and because a value formed from such arithmetic would be wrong without
   any sign of it.
6. The call does not fail. The level fails, and the whole tableau is discarded, because the interval of every earlier
   level contained the bad point as well. A new tableau then starts at half the failing step, and the call fails
   only if no tableau reaches two finite levels.

---

# Part II. The parts and their contracts

This part describes the components in the order in which a call meets them. For each component it says what the
component is for, what it needs, what it gives, how it fails and what uses it. Everything below the public layer
lives in `namespace nxx::deriv::detail`.

## II.1 The public types

**`error`** (50) is an enumeration with a single value, `non_finite`, which stands for every failure (Part I.5).
More values may be added later, so a `switch` on it should have a `default`. `std::format("{}", e)` writes the name
of the value, through the specialisation of `std::formatter` at the end of the header (1932).

**`Estimate<T>`** (78) is the result of a successful call. It holds `value` and `abs_error`, a `std::optional<T>`
that is empty for the stencils and holds the error estimate for the Ridders methods. It converts implicitly to `T`,
so that you can use it where a number is expected, and its `==` compares both members.

**`order`** (104) has the values `first` to `fourth`, which equal 1 to 4. It is a more readable alternative to the
integer N.

**The six method tags** (233-335) are empty types that only name a method: `Central<P>`, `Forward<P>` and
`Backward<P>`, each of which checks its P with a `static_assert`, and `Ridders`, `ForwardRidders` and
`BackwardRidders`. All the behaviour of a method lies in the functions that take its tag as a template argument.

## II.2 The public functions

**`derivative<M, N>(fn, x, h)`** (1746) and **`derivative<M, N>(fn, x)`** (1778).
- *Purpose.* They compute the N-th derivative of `fn` at `x` by the method `M`, with the step `h` or with the
  default step.
- *Needs.* Besides `real T`, the requires-clause checks `method<M>`, `valid_order<N>`, `callable<F, T>` and
  `exact_weights<M, N, T>` at compile time. `T` is deduced from `x` alone, and `h` is converted to `T`.
- *Gives.* A `std::expected<Estimate<T>, error>`.
- *Calls.* `derivative_with_step` when you pass a step, and `derivative_default` when you do not.

**The deprecated twins** (1801, 1822) are the same two overloads with one more constraint, `noisy<N, T>`, which
holds for an order above 1 in a coarse type such as `float`. When `noisy` holds, the twins are the more constrained
candidates and win overload resolution, and their `[[deprecated]]` attribute makes the compiler warn at your line.
They return the same result as the overloads they shadow.

**`default_step<M, N>(x)`** (1669) returns the step that `derivative<M, N>(fn, x)` uses. It is public so that you can
see the step, or repeat a rule at twice or half the step. For a stencil it returns eps^(1/(P+N)) max(|x|, 1). For
`Ridders` it returns max(|x|, 1) / 32 for f', and max(|x|, 1) / 4 for f'' to f''''. For the one-sided Ridders methods
it returns max(|x|, 1) / 32 for every order. For a non-finite x, the step it returns is not finite either.

**`derivative_of<M, N>(fn)`** (1914), which returns a **`DerivativeOf<M, N, G>`** (1846).
- *Purpose.* It turns the derivative into a callable `d`, for which `d(x)` equals `derivative<M, N>(fn, x)` bit for
  bit.
- *Holds.* A copy of `fn`, decayed, or a `std::reference_wrapper` to `fn` when you pass `std::ref(fn)`.
- *Calls.* `derivative_default` directly, not `derivative`, so that it never selects a deprecated twin. The warning
  would otherwise appear at the line inside the algorithm that calls `d`, where you could not silence it.

## II.3 The compile-time gates

Each gate is a concept or a `constexpr` value. When a gate fails, the overload is removed from the candidates, so a
wrong call gives a "no matching function" error instead of an error deep inside the header.

| Gate (line)                                    | True when                                        |
|------------------------------------------------|--------------------------------------------------|
| `valid_central(p)` (123)                       | p even, 2 to 10                                  |
| `valid_one_sided(p)` (135)                     | p from 1 to 6                                    |
| `valid_order<N>` (145)                         | N an integer (not bool) or an `order`, 1 to 4    |
| `stencil`, `extrapolation`, `method` (365-384) | M is one of the six tags with a valid P (closed) |
| `exact_weights<M, N, T>` (633)                 | T holds every integer of M's table for N         |
| `noisy<N, T>` (216)                            | N >= 2, T coarse, the warning not switched off   |
| `nxx::real<T>` (`math.hpp:42`)                 | T is a bounded, inexact, non-integer number type |
| `nxx::detail::callable<F, T>` (`math.hpp:96`)  | fn takes a `T const &` as an lvalue, returns a T |
| `nxx::detail::value_of<R, T>` (`math.hpp:80`)  | R converts to T; for a class T, is T or built-in |

`exact_weights` is built from two pieces: **`holds_integers<T>(v)`** (161), which is true when radix^digits > v,
and **`largest_weight_integer<M, N>`** (612), which is the largest integer in the table of `base<M>` for N. `noisy`
is built from **`coarse<T>()`** (181) and **`precision_warning`** (191-200), which the macro
`NUMERIXX_NO_PRECISION_WARNING` switches off. Both `holds_integers` and `coarse` decide with integers, because
`epsilon()` need not be `constexpr` for a user's type.

**`base<M>`** (392) is a mapping rather than a gate. It names the stencil whose table the method M evaluates: M
itself for a stencil, `Central<2>` for `Ridders`, and `Forward<1>` for the two one-sided Ridders methods.

## II.4 The dispatch

**`derivative_default<M, N>(fn, x)`** (1698).
- *Purpose.* It implements the overload without a step.
- *Does.* It checks that x is finite before it computes a step from x, because the step of a non-finite x would be
  NaN arithmetic. It then calls `derivative_with_step` with `default_step<M, N>(x)`. Because it uses the public
  `default_step`, the two overloads agree by construction.
- *Called by.* `derivative(fn, x)`, its deprecated twin, and `DerivativeOf`.

**`derivative_with_step<M, N>(fn, x, h)`** (1620).
- *Purpose.* It validates the run-time inputs once and chooses the engine.
- *Fails.* It returns `non_finite` if h is not positive and finite or x is not finite, before `fn` is called.
- *Chooses.* It chooses with `if constexpr`. For `BackwardRidders` it runs `ridders<Forward<1>, N>` on `Mirrored`
  at -x, and negates the value for odd N. For `Ridders` and `ForwardRidders` it runs `ridders<base<M>, N>`. For a
  stencil it runs `stencil_derivative<M, N>` and wraps the plain value into an `Estimate` without `abs_error`.

**`Mirrored<F, T>`** (1590) is a function object that holds a pointer to `fn`, and calling it with t returns fn(-t).
Negation is exact, so `fn` receives exactly the points x - k h. It is a struct rather than a lambda because MSVC
rejects the lambda in a constant evaluation.

## II.5 The engines

**`stencil_derivative<S, N>(fn, x, h)`** (1166), which returns `std::expected<T, error>`.
- *Purpose.* It evaluates one stencil in one pass.
- *Needs.* A positive and finite h, which the dispatch has checked. A non-finite x is caught by its first test.
- *Does.* It first checks with `fits` that every point and the divisor can be formed, and then follows one of three
  paths. For the two-node rules of f', which are `Central<2>`, `Forward<1>` and `Backward<1>`, it calls `difference`,
  which divides by the distance between the points as they were rounded. For `Central<2>` and f'' it calls
  `second_difference`, which uses the actual offsets of the points. For every other rule it checks that h moves x and
  that neighbouring points differ, calls `weighted_sum` with the table, and then uses `divide_by_powers` to divide
  the sum by D h and then N - 1 more times by h.
- *Fails.* It returns `non_finite` if the points or the divisor cannot be formed, if h is below the resolution of
  x, if a value of `fn` is not finite, or if a sum or the final quotient would overflow.
- *Gives.* The value alone, without an error estimate.

**`ridders<S, N>(fn, x, h)`** (2016), which returns `std::expected<Estimate<T>, Failure<T>>`.
- *Purpose.* It runs Ridders' extrapolation from the initial step h, with the base S, which is `Central<2>` or
  `Forward<1>`.
- *Does.* Before it calls `fn`, it asks `allows_two_levels` whether the steps from h on leave two consecutive levels,
  and it refuses h if they do not. It then evaluates fn(x) once, if the table of the base has the node 0, builds a
  `RiddersState<T>`, and calls the action `advance` until the action returns a result or the levels run out. Each call
  of `advance` tries one level: it checks the step with `check_step`, asks `ridders_level` for the value of the base
  rule and its floor, extrapolates the row with r = 4^j for the central base or 2^j for the one-sided base, and keeps
  the entry with the smallest error estimate, or an entry that equals its parent. A tableau ends when an entry equals
  its parent, after two levels without improvement, when the levels run out, or at the resolution of x. When a level
  fails, the action discards the tableau and starts a new one below the failing step. A finished tableau's result is
  untrusted when its error estimate is at least a quarter of the value's magnitude and far above its floor, and the
  action then keeps it and starts a new tableau below the smallest step it tried.
- *Limits.* It uses at most `ridders_levels` = 32 levels in all, restarts included (1457).
- *Gives.* The best entry of the first tableau whose result passes the trust test, with an `abs_error` that is the
  largest of three quantities: the entry's change from its parent, its floor, and its distance to the latest diagonal
  entry, each distance saturated at the largest value of T.
- *Fails.* It returns a `Failure<T>`. The reason is `invalid_argument` if h leaves no two consecutive levels, which
  `ridders` finds before it calls `fn`. It is `non_finite` if fn(x) is needed and is not finite, or if no tableau
  reached two consecutive levels whose entries are finite. It is `not_converged` if a tableau gave a result but
  none passed the trust test before the levels ran out or met the resolution of x, and only then is `best` filled,
  with the last untrusted result.

**`allows_two_levels<S, N>(x, h)`** (1689), which returns `bool`, and **`check_step<S, N>(x, h)`** (1640), which
returns a `step_check` (1612).
- *Purpose.* `check_step` is the one check of a step, which the level loop and the walk before `fn` share, so that
  the two cannot disagree. `allows_two_levels` is that walk.
- *Does.* `check_step` derives the reach q and the range of nodes lo to hi from the table of S for N. It returns
  `resolution` if the step is not positive or two neighbouring points coincide, `overflows` if `fits` refuses the
  step, which it does with a margin, so that the points and the divisor stay finite, and `passes` otherwise.
  `allows_two_levels` checks the steps h, h/2, h/4 and so on, as the loop would try them, one level of the budget
  each, and returns `true` at the first two consecutive steps that pass.
- *Gives.* `allows_two_levels` returns `false` at the first step at the resolution of x, or when the budget is spent,
  and `ridders` then refuses h.

**`RiddersState<T>`** (1732) and **`Candidate<T>`** (1709).
- *Purpose.* `RiddersState` is the state of one run of `ridders`: what changes from one level to the next, and
  nothing else.
- *Holds.* The two rows of the tableau, `previous` and `row`, each an array of 32 `Level<T>`, and the step of the
  next level, `h`, with its index `i` in the tableau. It also holds the levels left, `budget`, the best entry so far,
  `best`, which is a `Candidate<T>` with the entry's value, estimate and floor, the latest diagonal entry, `diagonal`,
  the count of levels in a row without improvement, `stall`, and the last result that failed the trust test,
  `untrusted`. x and fn(x) do not change during the run, so they are arguments of the action and not members.

**`advance<S, N>(fn, x, f0, s)`** (1933), which returns `std::optional<Estimate<T>>`.
- *Purpose.* It is the action: it tries one level at the step `s.h` and updates the state in place.
- *Does.* It checks the step with `check_step`, spends one level of the budget, computes the level with
  `ridders_level`, forms the new row with `extrapolate_row` (1777), and scans the row with `scan_row` (1820). When
  the scan or the budget ends the tableau, `end_tableau` (1888) computes the result and applies the trust test. A
  failed level, or an untrusted result, starts a new tableau below the last step tried, with `start_tableau` (1859).
  Otherwise the action halves the step for the next level. At the resolution of x it spends no level, sets the
  budget to 0 and ends the tableau.
- *Gives.* The result, where a tableau ends with one that passes the trust test, and nothing otherwise.

**`ridders_level<S, N>(fn, x, f0, h)`** (1522), which returns `std::expected<Level<T>, error>`.
- *Purpose.* It computes one entry of column 0: the value of the base rule of order N at the step h, together with
  its rounding floor, as a **`Level<T>`** (1484), which holds `value` and `floor`. The rows of the state hold
  `Level<T>` as well, so that every entry of the tableau carries its floor.
- *Does.* For f' and f'' it works from the points as they were rounded, with `difference`, `difference_of`,
  `second_difference` or `second_difference_of`, and computes the floor with `rounding_floor` or `second_floor`. For
  f''' and f'''' it applies the table of the base with the nominal step through `weighted_sum`, and its floor then
  has two parts: the rounding of the values of `fn`, and the rounding of the points multiplied by the slope of `fn`.
- *Needs.* `f0` = fn(x) when the table has the node 0, and a step that `check_step` has passed.
- *Fails.* It returns the error of the building block it calls, or `non_finite` where the quotient of its last branch
  overflows.

**`propagated_floor(f_new, f_old, factor)`** (1600) computes the floor of an extrapolated entry from the floors of
its two parents, as (r f_new + f_old) / (r - 1) for the column factor r, saturated at every step. Only the one-sided
methods use it, because their columns amplify rounding more. `extrapolate_row`, the one place that sets the floor of
an entry, calls it for them, and it gives every entry of the central tableau the floor of the newest level instead.

## II.6 The building blocks

The building blocks call `fn`. Each of them returns, beside its result, the values and spacings from which the
rounding floor is computed.

| Function (line)                  | Computes                                  | Gives                       |
|----------------------------------|-------------------------------------------|-----------------------------|
| `difference` (921)               | (fn(x_hi) - fn(x_lo)) / (x_hi - x_lo)     | `Difference<T>` (849)       |
| `difference_of` (893)            | the same from two values and dx           | `Difference<T>`             |
| `second_difference` (1013)       | the second difference on x_lo < x < x_hi  | `SecondDifference<T>` (938) |
| `second_difference_of` (977)     | the same from three values and offsets    | `SecondDifference<T>`       |
| `weighted_sum<Magnitude>` (1088) | sum_k c_k fn(x + k h)                     | `WeightedSum<T>` (1051)     |
| `rounding_floor` (875)           | the rounding error of a difference        | T, saturated                |
| `second_floor` (1037)            | the rounding error of a second difference | T, saturated                |
| `value_rounding` (795)           | eps abs(f), at least the subnormal step   | T                           |

- The differences divide by the distance between the points as they were rounded, not by the nominal h, because the
  rounding of the points would otherwise add an error as large as the one the method aims for.
- `weighted_sum` checks every value, every term and every partial sum before it forms it. With `Magnitude` set, it
  also sums |c_k| eps |f_k| for Ridders' floor, and it records the values of `fn` at the nodes -1 and +1, from which
  that floor takes the slope of `fn`.
- All of them fail with `non_finite` when a value is not finite, or when a difference, term, sum or quotient would
  overflow. `difference` also fails when its two points coincide.

## II.7 The tables and the steps

**`Table<Size>`** (405) holds the weights of one rule: `nodes`, which are strictly increasing integers,
`numerators` and `denominator`, which are integers as well and therefore exact in every T with 24 significant bits
or more, and `order`, the accuracy order P.

**`lagrange_table(nodes, n, p)`** (467) is `consteval`. It computes the weights for the n-th derivative on the given
nodes from the Lagrange formula, in exact rational arithmetic, and puts them over one denominator. A value that needs
more than 24 bits calls **`table_value_too_large`** (438), which is not `constexpr`, so the compilation stops.
**`factorial`** (427) computes the n! that the formula needs.

**`make_table<N>(Tag{})`** (521, 540, 557) is `consteval` and chooses the nodes of each family. `Central<P>` uses the
P + N - 1 integers around 0, leaving out 0 for odd N; `Forward<P>` uses 0 to P + N - 1; and `Backward<P>` uses
-(P + N - 1) to 0.

**`largest_node(t)`** (1126) returns K, the largest node in magnitude, so that all the points lie within K h of x.
**`reach(t)`** (1142) returns max(2K, D), which is the q that `fits` needs.

**`scale(x)`** (574) returns max(|x|, 1), the scale on which the default steps assume that `fn` varies.
**`stencil_step<P+N>(x)`** (598) returns eps^(1/(P+N)) times the scale, with the root computed by
**`math::root_epsilon`** (`math.hpp:138`). The divisors of Ridders' initial steps are **`ridders_divisors`** (1467),
{32, 4, 4, 4} for the orders 1 to 4, and **`one_sided_divisor`** (1477), 32 for every order. **`filled<N>(v)`** (1441)
makes an array of N copies of v, so that the element type need not be default-constructible. It takes any
copy-constructible type, because the rows of Ridders' state hold `Level<T>`, which is not a real type.

## II.8 Overflow-safe arithmetic and rounding

The helpers come in two kinds, because an overflow means different things in different places.

- **A predicate** is used where an overflow means failure. The caller tests the operation first and returns
  `non_finite` if it would overflow.
- **A saturating operation** is used where an overflow only means that the result is very large. It returns the
  largest value of the type instead. The rounding floors and the error estimates use these operations, because "at
  least the largest value" is still a correct statement about an error.

| Helper (line)                            | Kind       | Meaning                                        |
|------------------------------------------|------------|------------------------------------------------|
| `fits(x, h, q)` (651)                    | predicate  | every point x + k h and the divisor are finite |
| `sum_fits(a, b)` (670)                   | predicate  | a + b is finite, decided without forming it    |
| `quotient_fits(a, b)` (721)              | predicate  | a / b is finite, b > 0 (conservative)          |
| `product_fits(a, b)` (758)               | predicate  | a * b is finite, a >= 0, b >= 1                |
| `distance(a, b)` (686)                   | saturating | abs(a - b)                                     |
| `saturating_quotient(a, b)` (702)        | saturating | a / b, a >= 0, b > 0                           |
| `saturating_sum(a, b)` (736)             | saturating | a + b, a, b >= 0                               |
| `saturating_product(a, b)` (777)         | saturating | a * b, a, b >= 0                               |
| `divide_by_powers<N, S>(a, dh, h)` (823) | either     | a / (dh h^(N-1)), no spurious under/overflow   |

From `math.hpp`, the header uses **`math::abs`** and **`math::isfinite`** (`math.hpp:110-125`). They are written
with comparisons only, so that they work for any `real` and in a constant evaluation.

## II.9 The four rules in full

**1. Check before computing.** A constant evaluation, such as a `static_assert` or the initialiser of a `constexpr`
variable, rejects arithmetic that overflows or produces a NaN, and the program then does not compile. A check after
the arithmetic would come too late, so every operation that could overflow is preceded by a predicate (II.8), x and
h are validated before anything is computed from them (II.4), and the values of `fn` are tested before they enter a
sum. Part III, section A, explains this in detail.

**2. Any real type.** `T` may be `float`, `double`, `long double`, or a user's type such as one from
Boost.Multiprecision, and the code is written for all of them:
- Constants are written `T(1)` and `T(2)`, because a `double` literal would carry only 53 bits into a wider type.
- With Boost's expression templates, `a + b` is an object that refers to `a` and `b`, and if such an object is held
  in an `auto` variable, it can outlive them and dangle. Intermediate values are therefore declared `T const`, and
  expressions are wrapped in `T(...)` so that they are evaluated on the spot. For the same reason `fn` must return a
  `T` rather than an expression (`value_of`, II.3).
- Calls into the library are qualified, as in `detail::fits` and `math::abs`, so that argument-dependent lookup
  cannot pick a function with the same name from the namespace of your type.
- `T` need not be default-constructible, which is why `filled` exists, and nothing assumes that `epsilon()` is
  `constexpr`, which is why the gates decide with integers.

Part III, section B, explains these habits in detail.

**3. No silent overflow.** Every point, difference, term, sum and quotient is either checked, so that an overflow
becomes the error `non_finite`, or saturated, so that it becomes an estimate of at least the largest value. A result is
therefore never an infinity, a NaN or a 0 that came silently from an intermediate value that overflowed or underflowed,
and `divide_by_powers` keeps the divisions by the powers of h from doing either. Part III, section 6, explains the
helpers.

**4. Rounding is accounted for.** Ridders' error estimate is the change of an entry from its parent, but the
smallest of several noisy changes tends to be too small. Each level therefore carries a floor, the rounding error of
its value when `fn` is accurate to about eps. The floors come from `value_rounding`, `rounding_floor` and
`second_floor`, and from the two-part floor of f''' and f''''. `propagated_floor` carries them into the
extrapolated entries, and no estimate is allowed to fall below its floor. Part III, sections 7 and 9, explain the
floors.

## II.10 Check yourself

1. For `derivative(fn, NaN)`, which function returns the error, and why does it return it there rather than in the
   engine?
2. For `derivative<Central<2>>(fn, 1.0, 0.0)`, which function returns the error, and which test catches it?
3. `fn` returns infinity at x + h, for `Central<2>` and f'. Which function detects it?
4. Why are there both `sum_fits` and `saturating_sum`? Give a use of each.
5. Why does a `Table` hold integers over one denominator, rather than the weights as numbers of type T?
6. Would `derivative<Central<10>, 4>` compile for a half-precision type with 11 significant bits, and which gate
   decides?
7. What is the difference between `largest_node` and `reach`, and which function uses each of them?
8. Why does `derivative_of` call `derivative_default` rather than `derivative`?
9. In Ridders' method, what is the floor of an extrapolated entry for `Ridders`, and what is it for
   `ForwardRidders`?
10. What does `ridders` return when every tableau ended untrusted and the levels ran out?

### Answers

1. `derivative_default` returns it. It checks x before it computes `default_step(x)`, because computing a step from
   a NaN would be NaN arithmetic, which a constant evaluation rejects (rule 1).
2. `derivative_with_step` returns it, through the test `!(h > T(0))`. The test is written that way so that a NaN h
   fails it as well, since `h > T(0)` is false for a NaN.
3. `difference_of` detects it. `stencil_derivative` calls `difference` on its two-node path, and `difference` calls
   `difference_of`, which tests both values with `math::isfinite` before it subtracts them.
4. A value that would overflow is a failure, so `sum_fits` guards the sums in `weighted_sum` and in Ridders'
   extrapolation, which then return `non_finite`. An estimate that would overflow is still an estimate, so
   `saturating_sum` adds the two parts of a floor and returns the largest value when their sum would overflow.
5. Integers are exact in every type with 24 significant bits or more, so the rule keeps its accuracy order in any
   `T`, and the tables are built once, at compile time, without knowing `T`. A weight such as -2/3 stored as a
   `T` would be rounded, and rounded differently in every type.
6. It would not compile. `exact_weights` fails, because the largest integer in the table, 6,222,216, needs 23 bits.
   The overload is removed, and no other overload matches the call.
7. `largest_node` returns K, the node farthest from 0, which `ridders_level` uses for the rounding of the points.
   `reach` returns max(2K, D), which `stencil_derivative` and `check_step` pass to `fits`.
8. It calls `derivative_default` so that it never selects a deprecated twin. The warning would otherwise appear
   inside the algorithm that calls `d`, in a header, where you could not silence it at your own line.
9. For `Ridders` it is the floor of the newest level. For `ForwardRidders` it is `propagated_floor` of the floors of
   the two parents, because the columns of the one-sided method, which divide by 2^j - 1, amplify rounding more.
10. It returns a `Failure<T>` with the reason `not_converged`, whose `best` holds the last untrusted result, the one
    from the smallest steps. Its `abs_error` is large, at least a quarter of the value's magnitude as computed in
    `T`, and the caller decides whether to use it.

---

# Part III. How the parts work

Part III goes through every declaration together with its code, and it still has its earlier order. It opens with
two sections on the rules of II.9 (A and B) and the map (0). The public vocabulary and a call followed from the top
come next (1 and 2), then the parts from the bottom of the call path upwards (3 to 9), and then the remaining public
pieces (10 to 12), the habits (13) and the questions (14). Each section shows the exact code of every function it
explains, copied from the header with the doc comments removed, since the text explains them, and with the `//`
comments kept, so that you do not need the header open beside it. Some fragments of code are repeated in a shortened
form inside the explanations, and they are marked as such. Notes marked **C++ note** explain a language feature
where the code uses one that is not everyday C++.

The numbers in the examples come from running the library, compiled with GCC 16, in double. The library does not
expose the inside of Ridders' method, so the tables that show it come from the Python prototype
`.scratch/onesided/ridders5.py`, which gives the same results bit for bit.

## A. Constant evaluation, and why the code checks before it computes

Every function in the header is `constexpr`, and some are `consteval`. That means a derivative can be computed while
the program is compiled, as in

```cpp
static_assert(derivative<Central<2>>([](double x) { return x * x; }, 3.0, 0.5)->value == 6.0);
```

The test suite has many such `static_assert`s. They prove that the arithmetic is exact where it should be, and they
run on every compiler.

**The cost is a strict rule.** In a constant expression, an operation that produces a NaN is not allowed, and on GCC
an overflow to infinity is not allowed either. Such an operation doesn't give a NaN or inf value that you could test
afterwards; it makes the expression non-constant, which is a **compile error**. At run time, `x / 0.0` gives `inf`
and you can test it; in a `static_assert` it fails the build.

The library promises that every failure is an *error value* (`error::non_finite`), at run time and at compile time
alike. Hence the habit you will see everywhere below: **check whether an operation would overflow, and only then
do it**. Section 6 contains the helpers that answer "would `a + b` overflow?" without computing `a + b`. Without
constant evaluation, half of that code would be unnecessary.

## B. User-defined real types and expression templates

The algorithms accept any type `T` that satisfies the concept `nxx::real` (`math.hpp:42`): `float`, `double`,
`long double`, or a user type such as Boost.Multiprecision's `cpp_bin_float_50` (50 decimal digits). This shapes the
code in three ways.

**The concept** (math.hpp, lines 32-56; its `//` comment explains each requirement):

```cpp
// Constructible from int, because constants are written T(1), T(2): a double literal would silently lose precision
// in a wider type. The operators' results need only convert to T, because Boost.Multiprecision with expression
// templates returns an expression object from a + b, not a T. The numeric_limits members are those the headers
// read: radix and digits in constant expressions (the exact-weights and float-warning constraints of derivative),
// radix at least 2 because root_epsilon and the overflow guards scale by it, digits at least 2 because with one
// digit epsilon is 1 and no relative accuracy is expressible; epsilon() and max() are copy-initialised into T,
// while denorm_min() is read as T(denorm_min()), so a type that inherits
// numeric_limits<double> and constructs from double only explicitly is accepted. An object type first: for a
// function type, which overload resolution may try as a deduced T (a derivative passed as a free function), the
// standard library's numeric_limits is ill-formed, a hard error rather than a failed constraint.
template<typename T>
concept real = std::is_object_v<T> && std::numeric_limits<T>::is_specialized && !std::numeric_limits<T>::is_integer
               && std::numeric_limits<T>::is_bounded && !std::numeric_limits<T>::is_exact
               && std::constructible_from<T, int> && std::copyable<T> && std::totally_ordered<T>
               && requires(T const a, T const b) {
                      requires std::numeric_limits<T>::radix >= 2 && std::numeric_limits<T>::digits >= 2;
                      { std::numeric_limits<T>::epsilon() } -> std::convertible_to<T>;
                      { (std::numeric_limits<T>::max)() } -> std::convertible_to<T>;
                      requires std::constructible_from<T, decltype(std::numeric_limits<T>::denorm_min())>;
                      { a + b } -> std::convertible_to<T>;
                      { a - b } -> std::convertible_to<T>;
                      { a * b } -> std::convertible_to<T>;
                      { a / b } -> std::convertible_to<T>;
                      { -a } -> std::convertible_to<T>;
                  };
```

**1. Constants are written `T(1)`, `T(2)`, never `1.0`.** A `double` literal has 53 bits. In a 50-digit type,
`T(0.1)` is the 50-digit value of the double nearest 0.1, not 0.1. Small integers are exact in every type, so the
code only ever writes integers.

**2. Expression templates, and why the code never writes `auto` for a number.** Boost.Multiprecision, by default,
doesn't compute `a + b` when you write it. It returns a small object that *remembers* "a plus b", and the sum is
computed later, when the object is assigned to a number. This lets a chain like `a + b * c` run without temporaries.
The catch: the object holds *references* to `a` and `b`. Write `auto s = a + b;` and `s` is that object, not a
number. If `a` was a temporary, `s` now refers to a destroyed value. So the code writes `T const s = T(a + b);`, or
wraps an expression in `T(...)`, to force evaluation on the spot. You'll see `T(...)` wrapped around many expressions
that look as if they didn't need it; that is why.

The same danger applies to what `fn` returns. A `fn` written as `return t * t;` for a Boost type with expression
templates (`cpp_dec_float_50`, for instance) returns an object that refers to `fn`'s parameter `t`, which is gone by
the time the library converts the object to `T`. Nothing could catch that at run time, so the library rejects it at
compile time: `fn` must return `T` itself, a built-in number, or, for a built-in `T`, anything convertible to it
(the concept `value_of`, section 2). The user writes `return T(t * t);`.

**3. Calls into the library are qualified (`detail::fits(...)`, `math::abs(...)`).** C++ looks up an unqualified
function name in the namespaces of its arguments too: this is argument-dependent lookup, ADL. If a user's type `T`
lives in a namespace that also has a function `fits`, an unqualified `fits(x, h, q)` might call the user's function.
Qualifying the name prevents that.

---

## 0. The map

| Lines     | What                                                                        | Section |
|-----------|-----------------------------------------------------------------------------|---------|
| 1-38      | file comment, includes                                                      |         |
| 50-109    | public types: `error`, `Estimate<T>`, `order`                               | 1       |
| 112-219   | compile-time gates: valid orders, exactness, the float warning              | 3       |
| 222-330   | public method tags                                                          | 1       |
| 332-389   | which types are methods; `base<M>`                                          | 3       |
| 391-558   | weight tables: `Table`, `lagrange_table`, `make_table`                      | 4       |
| 560-629   | default stencil step; `exact_weights`                                       | 5, 3    |
| 631-836   | overflow-safe arithmetic                                                    | 6       |
| 838-1143  | building blocks: differences, rounding floors, weighted sums                | 7       |
| 1145-1219 | `stencil_derivative`: the fixed-step methods                                | 8       |
| 1433-2045 | Ridders: constants, `Level`, `check_step`, the state, `advance`, `ridders`   | 9       |
| 1577-1640 | `Mirrored`, `derivative_with_step`                                          | 10, 2   |
| 1644-1705 | `default_step`, `derivative_default`                                        | 5, 2    |
| 1707-1824 | the four public `derivative` overloads                                      | 2       |
| 1826-1911 | `derivative_of`                                                             | 11      |
| 1915-1951 | `std::formatter<error>`                                                     | 12      |

From `math.hpp` the header uses:

- the concept `nxx::real` and `nxx::detail::callable`;
- `math::abs` and `math::isfinite`, written with comparisons only so that they work for any `real` and in constant
  expressions;
- `math::root_epsilon`.

**The includes** (deriv.hpp, lines 22-38):

```cpp
#pragma once

#include <numerixx/math.hpp>

#include <array>
#include <concepts>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <string_view>
#include <type_traits>
#include <utility>
```

**The two helpers** (math.hpp, lines 110-125):

```cpp
template<real T>
constexpr T abs(T const &x)
{
    if (x < T(0)) return T(-x); // T(...) evaluates a possible expression template
    return x;
}

// A NaN is the only value that compares unequal to itself. max is parenthesised so that a max macro, as defined
// by <windows.h>, cannot expand there.
template<real T>
constexpr bool isfinite(T const &x) { return x == x && math::abs(x) <= (std::numeric_limits<T>::max)(); } // NOLINT
```

**The call path.** A call goes through three layers.

1. **The public `derivative` overloads** check, at compile time, that the call makes sense.
2. **Two internal functions** check the run-time inputs and choose the algorithm.
3. **One of two engines** does the work.

```
derivative<M, N>(fn, x [, h])                     public, 4 overloads (2 plain + 2 deprecated twins)
 |-- without h: detail::derivative_default        checks x, then h = default_step<M, N>(x)
 `-- detail::derivative_with_step                 checks h, then chooses by M:
      |-- a stencil (Central/Forward/Backward<P>) -> detail::stencil_derivative<M, N>
      |-- Ridders, ForwardRidders                 -> detail::ridders<base<M>, N>
      `-- BackwardRidders                         -> detail::ridders<Forward<1>, N> on fn(-t) at -x,
                                                     the value negated for odd N
```

Everything below `derivative` lives in `namespace detail`. It isn't part of the public API, and the Doxygen comments
there are hidden from the user documentation by `@cond INTERNAL`. The header opens and closes `namespace detail`
four times, between the public declarations; those namespace lines, and `namespace nxx::deriv` around everything,
are the only code lines this document leaves out.

---

## 1. The public vocabulary (lines 43-109, 222-335)

### `error` (50-58)

```cpp
enum class error {
    non_finite
};
```

There is only one enumerator. Every failure maps to it:

- `x` isn't finite;
- the step isn't positive and finite;
- `fn` returned inf or NaN;
- something would overflow;
- the step is so small that `x + h` rounds back to `x`.

A single code is enough for now because the caller's response is the same in every case: this point and step don't
give a derivative. The doc comment says more values may be added later. That is why it tells callers to test for
success (`if (r)`) rather than compare with `error::non_finite`, and to give a `switch` on it a `default`. Section 12
explains how it prints.

### `Estimate<T>` (78-95)

```cpp
template<real T>
struct Estimate
{
    T value;

    std::optional<T> abs_error;

    constexpr operator T() const { return value; }

    friend constexpr bool operator==(Estimate const &, Estimate const &) = default;
};
```

This is what a successful call returns: the derivative, and an estimate of its absolute error when the method can
give one. The stencils can't, so `abs_error` is a `std::optional`, empty for them.

**It is a plain aggregate.** There are no constructors, so the code builds it with braces:
`Estimate<T>{ d, std::nullopt }`.

**The implicit conversion to `T`.** This lets you write `double s = *r;` and use the estimate where a number is
expected, as most callers want just the value. The doc comment lists where the conversion surprises:

- `if (*r)` *compiles*, but it tests the value against 0 through the conversion, not whether there is a result.
  Clang with `-Wfloat-conversion` rejects it.
- `auto v = *r;` gives you an `Estimate`, not a `double`.
- `int n = *r;` silently truncates.

**The defaulted `==`.** Without it, `a == b` on two Estimates would still compile: both would convert to `T` and
only the values would be compared, ignoring `abs_error`. The defaulted operator compares both members, which is what
equality should mean.

### `order` (104-109)

```cpp
enum class order : int {
    first = 1,
    second = 2,
    third = 3,
    fourth = 4
};
```

It exists only for readability: `derivative<Ridders, order::second>` reads better than `derivative<Ridders, 2>`, and
the two mean the same. It is a *scoped* enum, so `first` and `second` don't leak into `nxx::deriv`, and an `order`
doesn't convert to `int` by accident. That last property is why the public templates take their order as `auto N`
rather than `int N` (section 2).

### The method tags (222-335)

```cpp
template<int P>
struct Central
{
    static_assert(detail::valid_central(P), "Central<P> needs an even order P from 2 to 10");
};

template<int P>
struct Forward
{
    static_assert(detail::valid_one_sided(P), "Forward<P> needs an order P from 1 to 6");
};

template<int P>
struct Backward
{
    static_assert(detail::valid_one_sided(P), "Backward<P> needs an order P from 1 to 6");
};

struct Ridders
{
};

struct ForwardRidders
{
};

struct BackwardRidders
{
};
```

**C++ note: tag types.** These six types have no members and no code. They are *tags*: their only job is to be
passed as a template argument, `derivative<Ridders>(...)`, so that the compiler can choose an algorithm with
`if constexpr` or overloading. At run time they don't exist. The algorithms themselves are free functions in
`detail`.

**What the `static_assert` does, and doesn't do.** The assertion in `Central<P>` fires only when the *body* of
`Central<3>` is instantiated, for example by writing `Central<3>{}`. Merely naming `Central<3>` as a template
argument, as in `derivative<Central<3>>(fn, x)`, doesn't instantiate its body. That call is rejected earlier and more
quietly, by the constraint `method<M>` (section 3), so `derivative` with a bad order is "no matching function", not a
hard error. The test `tests/test_stencils.cpp:109-112` relies on exactly this. The `static_assert` is a second line of
defence for someone who creates an invalid tag object directly.

**The doc comments are the user-facing specification.** The comments on these tags (accuracy, cost, default step,
limits, examples) are what users read in the documentation. This document explains the code that makes those statements
true.

---

## 2. Following a call from the top (lines 1710-1829, 1620-1643, 1698-1706)

Take `derivative<Central<2>>(fn, 1.0)` and follow it down.

### The four public overloads

| Lines | Signature                                                          | Extra constraint         |
|-------|--------------------------------------------------------------------|--------------------------|
| 1742  | `derivative(F &&fn, T const &x, std::type_identity_t<T> const &h)` | none                     |
| 1773  | `derivative(F &&fn, T const &x)`                                   | none                     |
| 1796  | same as 1742, marked `[[deprecated("...")]]`                       | `&& detail::noisy<N, T>` |
| 1817  | same as 1773, marked `[[deprecated("...")]]`                       | `&& detail::noisy<N, T>` |

**The code** (deriv.hpp, lines 1744-1829; the two `//` lines belong to the first overload):

```cpp
// h is a non-deduced context (type_identity_t), so T comes from x alone and a double step converts to a
// multiprecision T instead of making deduction fail. N is auto, because the scoped order does not convert to int.
template<typename M = Central<2>, auto N = 1, real T, typename F>
requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
         && detail::exact_weights<M, N, T>
[[nodiscard]] constexpr std::expected<Estimate<T>, error>
    derivative(F &&fn, T const &x, std::type_identity_t<T> const &h)
{
    // Qualified, so that argument-dependent lookup cannot pick a function from the namespace of T or F.
    return detail::derivative_with_step<M, static_cast<int>(N)>(fn, x, h);
}

template<typename M = Central<2>, auto N = 1, real T, typename F>
requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
         && detail::exact_weights<M, N, T>
[[nodiscard]] constexpr std::expected<Estimate<T>, error> derivative(F &&fn, T const &x)
{ return detail::derivative_default<M, static_cast<int>(N)>(fn, x); }

template<typename M = Central<2>, auto N = 1, real T, typename F>
requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
         && detail::exact_weights<M, N, T> && detail::noisy<N, T>
[[deprecated(
    "derivatives above the first in a type with 7 or fewer significant digits keep few correct digits: "
    "use double, or silence this warning at the call or with NUMERIXX_NO_PRECISION_WARNING")]] [[nodiscard]]
constexpr std::expected<Estimate<T>, error> derivative(F &&fn, T const &x, std::type_identity_t<T> const &h)
{ return detail::derivative_with_step<M, static_cast<int>(N)>(fn, x, h); }

template<typename M = Central<2>, auto N = 1, real T, typename F>
requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
         && detail::exact_weights<M, N, T> && detail::noisy<N, T>
[[deprecated(
    "derivatives above the first in a type with 7 or fewer significant digits keep few correct digits: "
    "use double, or silence this warning at the call or with NUMERIXX_NO_PRECISION_WARNING")]] [[nodiscard]]
constexpr std::expected<Estimate<T>, error> derivative(F &&fn, T const &x)
{ return detail::derivative_default<M, static_cast<int>(N)>(fn, x); }
```

Each one is a one-line body that forwards to `detail`. All four carry the same core constraint:

```cpp
template<typename M = Central<2>, auto N = 1, real T, typename F>
requires detail::method<M> && detail::valid_order<N> && nxx::detail::callable<F, T>
         && detail::exact_weights<M, N, T>
```

Read it as: M is one of the six methods, N is an order from 1 to 4, `fn` can be called with a `T` and returns a
`T` (not an expression, section B), and `T` can hold the method's integer weights exactly. If any of these fails, the
overload isn't a candidate, and the compiler reports that no overload matches.

### Why there are "deprecated twins"

The user decided that a derivative above the first in `float` (or any type as coarse) should produce a compiler
warning, because the result has few correct digits. The question was how to produce a warning that:

1. appears at the **user's** line, not deep inside the header;
2. can be silenced at that line with the usual pragma;
3. leaves the result unchanged.

A `static_assert` is an error, not a warning. A `#warning` can't depend on template arguments. But
`[[deprecated("message")]]` on a function makes every compiler warn **wherever that function is called**, with the
message, at the call site.

So for every plain overload there is a twin with the same signature, the same body, the `[[deprecated]]` attribute,
and one extra constraint, `noisy<N, T>`, which is true only for "N >= 2 in a coarse type". The compiler picks the
twin only in exactly those cases, and the next note explains how.

**C++ note: constraint subsumption.** When two overloads both match and are otherwise equally good, C++20 picks the
*more constrained* one. One constraint is more constrained than another if it implies it, in the formal sense the
standard calls *subsumption*. The twin's constraint is `A && B && C && D && noisy`; the plain one is `A && B && C &&
D`, written with the very same concepts. So the twin's constraint implies the plain one, and when both are
satisfied, the twin wins. When `noisy` is false, the twin isn't viable, and the plain overload is the only
candidate. No ambiguity is possible either way.

The twins' doc comments say how to silence the warning: `#pragma` with `-Wdeprecated-declarations` (GCC, Clang) or
C4996 (MSVC) around the call, or define `NUMERIXX_NO_PRECISION_WARNING` to switch it off everywhere.

### The details of the signature

**`auto N = 1` instead of `int N = 1`.** A non-type template parameter declared `auto` accepts a value of any type.
That lets `N` be `2`, `std::size_t(2)` (handy in generic code over index sequences) or `order::second`, which, being
a scoped enum, wouldn't convert to an `int` parameter. `valid_order<N>` (section 3) then checks that it is one of the
allowed types and values, and the body converts it with `static_cast<int>(N)` once, so everything below works with a
plain `int`.

**`std::type_identity_t<T> const &h`.** Without it, `T` would be deduced from both `x` and `h`. Then
`derivative(fn, cpp_bin_float_50(1), 1e-3)` would deduce `T` as `cpp_bin_float_50` from `x` and as `double` from
`h`, a conflict, so the call fails.

**C++ note: non-deduced contexts.** `std::type_identity_t<T>` is just `T`, but written through a type alias that the
compiler can't "see through" when it deduces template arguments. A parameter of that form doesn't take part in
deduction. So `T` comes from `x` alone, and `h` is then converted to that `T`. A `double` step works for any `T`.

**`F &&fn`, but `fn` is passed on as a plain lvalue.**

**C++ note: forwarding references.** `F &&` in a deduced context binds to anything: a temporary lambda, a named
function object, a function. It would usually be passed on with `std::forward<F>(fn)`. Here it is deliberately
passed as `fn`, a named lvalue, because the algorithms call `fn` many times. Moving from it on the first call would
break the second.

For the same reason the check `nxx::detail::callable<F, T>` (`math.hpp:96`) asks whether `F &` (an lvalue) can be
invoked with a `T const &` (a constant lvalue). It checks the exact way the library will call it. The algorithms
always call `fn` with a *named* `T const` variable, never a temporary. So a user callable that only accepts lvalues
works, and so does a member function pointer such as `&MyType::square`, through `std::invoke`.

**The concepts** (math.hpp, lines 80-83 and 96-97):

```cpp
template<typename R, typename T>
concept value_of = std::convertible_to<R, T>
                   && (!std::is_class_v<T> || std::same_as<std::remove_cvref_t<R>, T>
                       || std::is_arithmetic_v<std::remove_cvref_t<R>>); // return T, not an expression

template<typename F, typename T>
concept callable = std::invocable<F &, T const &> && value_of<std::invoke_result_t<F &, T const &>, T>;
```

`value_of` is the rule of section B on what `fn` returns. For a built-in `T` it only asks for a conversion, since a
`float` or an `int` holds no references. For a class type `T` it asks for `T` itself (by value or by reference) or a
built-in arithmetic type, which excludes an expression template. A reference to `T` is allowed: it is part of `fn`'s
signature, compilers warn when it refers to a local, and a reference to a member of `fn` is valid. The comment above
`value_of` (math.hpp, lines 62-79) gives the full reasoning.

**The order of the constraints matters.** `exact_weights<M, N, T>` builds the weight table of method M for order N,
which is only possible for a valid method and order. C++ checks a `&&` of constraints left to right and stops at the
first false one, like `&&` at run time. Placing `exact_weights` after `method<M>` and `valid_order<N>` means the
table is only built when it can be. Otherwise an invalid M would produce a hard error inside the table generator
instead of a clean "no matching overload". The comment at lines 626-627 records this.

**`[[nodiscard]]`.** It makes the compiler warn if the result is ignored. A computed derivative that nobody reads is
almost certainly a bug.

**The body is one line.** For instance:

```cpp
return detail::derivative_with_step<M, static_cast<int>(N)>(fn, x, h);
```

It is qualified (`detail::...`) because of ADL (section B).

### `derivative_default` (1698-1706): the overload without a step

```cpp
template<typename M, int N, real T, typename F>
constexpr std::expected<Estimate<T>, error> derivative_default(F &fn, T const &x)
{
    // Checked first, so that a non-finite x is an error value in constant expressions too: its step would be
    // NaN or infinite, and Clang rejects arithmetic that produces a NaN at compile time.
    if (!math::isfinite(x)) return std::unexpected(error::non_finite);
    // The public default_step, so that derivative(fn, x) and derivative(fn, x, default_step(x)) agree.
    return detail::derivative_with_step<M, N>(fn, x, nxx::deriv::default_step<M, N>(x));
}
```

This function computes the default step and passes it on. Two details matter.

- **It checks `x` first.** The default step is computed from `|x|`, and for a NaN `x` it would be a NaN. Clang
  refuses NaN-producing arithmetic in constant evaluation (section A), so without this check
  `derivative(fn, NaN)` in a `static_assert` would be a compile error rather than an error value.
- **It calls the public `default_step`.** It doesn't compute the step privately. So `derivative(fn, x)` and
  `derivative(fn, x, default_step(x))` are the same computation by construction, a promise the documentation makes.
  A user can call `default_step` to see the step, or to try twice and half that step.

**C++ note: `std::expected` and `std::unexpected`.** `std::expected<V, E>` holds either a `V` (success) or an `E`
(failure). `return std::unexpected(error::non_finite);` creates the failure state. On the caller's side, `if (r)`
tests for success, `r->value` and `*r` read the success value, and `r.error()` reads the error. `.transform(f)`
applies `f` to the success value and passes a failure through unchanged; the library uses it in a few places.

### `derivative_with_step` (1620-1643): validate the step, then choose the engine

**The code** (deriv.hpp, lines 1620-1643):

```cpp
template<typename M, int N, real T, typename F>
constexpr std::expected<Estimate<T>, error> derivative_with_step(F &fn, T const &x, T const &h)
{
    // The step and the point are the caller's input, often computed: validated here, before fn is called, the
    // same way in debug and release builds and in constant expressions (comparisons only, so a NaN is no
    // arithmetic). Ridders evaluates fn(x) before its first overflow check; a stencil's check rejects a
    // non-finite x as well.
    if (!(h > T(0)) || !math::isfinite(h) || !math::isfinite(x)) return std::unexpected(error::non_finite);
    if constexpr (std::same_as<M, BackwardRidders>) {
        // ForwardRidders on fn(-t) at -x. Negation is exact and rounding symmetric, so fn receives exactly the
        // points x - k h, and the result is that of a backward base by construction; a Backward<1> table would
        // sum its terms from x - N h and round differently. The N-th derivative changes sign for odd N.
        Mirrored<F, T> mirrored{ std::addressof(fn) };
        return detail::ridders<Forward<1>, N>(mirrored, T(-x), h).transform([](Estimate<T> e) {
            if constexpr (N % 2 == 1) e.value = T(-e.value);
            return e;
        });
    } else if constexpr (detail::extrapolation<M>) {
        return detail::ridders<detail::base<M>, N>(fn, x, h);
    } else {
        return detail::stencil_derivative<M, N>(fn, x, h).transform(
            [](T const &d) { return Estimate<T>{ d, std::nullopt }; });
    }
}
```

**First, the step and the point are checked:**

```cpp
if (!(h > T(0)) || !math::isfinite(h) || !math::isfinite(x)) return std::unexpected(error::non_finite);
```

It is written as `!(h > 0)` rather than `h <= 0` on purpose. Every ordered comparison (`<`, `<=`, `>`, `>=`) with a NaN
is false, so `h <= 0` is false for a NaN `h` and would let it through; `!(h > 0)` is true for a NaN and rejects it. This
is a run-time check, not an `assert`. A step is a user input, often computed, so a bad one is an expected failure rather
than a programming error, and inputs are validated at the boundary.

**Then `if constexpr` chooses the engine** (shortened from the code above):

```cpp
if constexpr (std::same_as<M, BackwardRidders>) {
    // run the forward Ridders engine on the mirrored function (section 10)
} else if constexpr (detail::extrapolation<M>) {
    return detail::ridders<detail::base<M>, N>(fn, x, h);
} else {
    return detail::stencil_derivative<M, N>(fn, x, h).transform(
        [](T const &d) { return Estimate<T>{ d, std::nullopt }; });
}
```

**C++ note: `if constexpr`.** The condition is evaluated at compile time, and the branches not taken are discarded:
not compiled for this instantiation. So `derivative<Central<2>>` contains no Ridders code at all, and no run-time
test of the method happens. Each method and order is its own separately compiled function.

**The stencil branch converts the result.** `stencil_derivative` returns `std::expected<T, error>`, a plain number.
`.transform` wraps a success into an `Estimate` with no error estimate and passes a failure through unchanged.

**Why `x` is checked here, once.** The Ridders engine evaluates `fn(x)` before it calls `fits`, so a non-finite `x`
must be stopped before the engine starts. A stencil's engine starts with `fits()`, which would reject it anyway
(`abs(NaN) <= ...` is false) with the same error, so one check at the top covers every method and changes no
result. Until 5f84e14 the check sat in each Ridders branch instead.

---

## 3. Compile-time gates (lines 112-219, 337-394, 602-634)

These pieces decide, while the call is compiled, whether it is allowed and whether it warns. They are all
`constexpr` functions, variable templates or concepts, and none of them runs at run time.

### The allowed orders (123-148)

```cpp
constexpr bool valid_central(int p) { return p >= 2 && p <= 10 && p % 2 == 0; }

constexpr bool valid_one_sided(int p) { return p >= 1 && p <= 6; }
```

**Why central orders are even.** A central rule's error has even powers of `h` only, so its order is always
even.

**Why the caps.** They are design decisions backed by numbers, as the comments explain. A higher order needs more
points and larger weights. The rounding error grows with the sum of the absolute weights, and beyond these caps the
gain in accuracy is small. For example, `Forward<7>` would improve the best f' error by only about 14%, and
`Forward<8>` not at all.

`valid_order<N>` (145-148) is the concept for the derivative order:

```cpp
template<auto N>
concept valid_order =
    (std::integral<decltype(N)> && !std::same_as<decltype(N), bool> && N >= 1 && N <= 4)
    || (std::same_as<decltype(N), order> && static_cast<int>(N) >= 1 && static_cast<int>(N) <= 4);
```

Any integer type except `bool` (`derivative<M, true>` would be silly), or the enum `order`, with a value from 1 to 4.
An integer is compared *in its own type*. Had it been cast to `int` first, a huge `std::size_t` value could wrap
around into 1..4.

### Which types are methods (344-394)

```cpp
template<typename S>
inline constexpr bool is_stencil = false;

template<int P>
inline constexpr bool is_stencil<Central<P>> = valid_central(P);

template<int P>
inline constexpr bool is_stencil<Forward<P>> = valid_one_sided(P);

template<int P>
inline constexpr bool is_stencil<Backward<P>> = valid_one_sided(P);

template<typename S>
concept stencil = is_stencil<S>;

template<typename M>
concept extrapolation =
    std::same_as<M, Ridders> || std::same_as<M, ForwardRidders> || std::same_as<M, BackwardRidders>;

template<typename M>
concept method = stencil<M> || extrapolation<M>;
```

**C++ note: variable templates with partial specialisation.** `is_stencil<S>` is a `bool` constant that depends on a
type. The general version says `false`. The specialisations say: "if S has the form `Central<P>` for some P, the
value is `valid_central(P)`". This is the standard way to ask "is S an instance of the template `Central`, and with
which P?". Matching the form `Central<P>` only looks at the type's *name*; it doesn't instantiate `Central<P>`'s
body, so its `static_assert` doesn't fire. A bad P simply gives `false`.

**`method` is closed on purpose.** It lists exactly six kinds of types. A user can't create a new method by writing a
new tag type: `derivative` would reject it. This was a deliberate design decision (`docs/design.md`). An open "method
protocol" was discussed and deferred until a second algorithm in the library needs it.

**`base<M>` (392-394)** maps each method to the stencil whose weight table it evaluates:

```cpp
template<typename M>
using base = std::
    conditional_t<std::same_as<M, Ridders>, Central<2>, std::conditional_t<extrapolation<M>, Forward<1>, M>>;
```

`std::conditional_t<cond, A, B>` is a compile-time "if": the type A if `cond` is true, else B. So:

- `Ridders` maps to `Central<2>`, because Ridders extrapolates the simplest central rule;
- `ForwardRidders` and `BackwardRidders` map to `Forward<1>` (`BackwardRidders` too, because it runs the forward
  engine on a mirrored function, section 10);
- a stencil maps to itself.

Two places use it: the exact-weights check (just below), and the dispatch in `derivative_with_step`.

### Can `T` hold the weights exactly? (160-169, 612-634)

**The code** (deriv.hpp, lines 160-169, 612-634):

```cpp
template<typename T>
constexpr bool holds_integers(long long v)
{
    long long power = 1;
    for (int i = 0; i < std::numeric_limits<T>::digits; ++i) {
        power *= std::numeric_limits<T>::radix;
        if (power > v) return true;
    }
    return false;
}

template<typename M, int N>
inline constexpr long long largest_weight_integer = [] {
    constexpr auto table = detail::make_table<N>(detail::base<M>{});
    long long v = table.denominator;
    for (int const c : table.numerators) v = c < -v ? -c : (c > v ? c : v);
    return v;
}();

template<typename M, auto N, typename T>
concept exact_weights = detail::holds_integers<T>(detail::largest_weight_integer<M, static_cast<int>(N)>);
```

Each rule's weights are stored as integers over a common denominator (section 4). If `T` can't represent those
integers exactly, the weights are rounded, the cancellation of the error terms is no longer exact, and the rule
silently loses its order. Every type with at least 24 significant bits, float and above, holds every table, but a
16-bit "half" type does not. Three pieces handle this:

- **`holds_integers<T>(v)` (160)** decides whether every integer from 0 to `v` is exact in `T`. A floating-point type
  with `digits` significant digits in base `radix` represents every integer below `radix^digits` exactly. The
  function multiplies `power` by the radix, `digits` times, and returns `true` as soon as `power > v`. It works in
  `long long` and stops early, so it never overflows; for `double` it would otherwise compute 2^53. Integer
  arithmetic is used because `std::numeric_limits<T>::epsilon()` isn't guaranteed to be `constexpr` for a user
  type, while `radix` and `digits` are.
- **`largest_weight_integer<M, N>` (612-618)** is the largest integer in method M's table for order N: the largest
  numerator in absolute value, or the denominator, whichever is larger.

  ```cpp
  template<typename M, int N>
  inline constexpr long long largest_weight_integer = [] {
      constexpr auto table = detail::make_table<N>(detail::base<M>{});
      long long v = table.denominator;
      for (int const c : table.numerators) v = c < -v ? -c : (c > v ? c : v);
      return v;
  }();
  ```

  **C++ note: an immediately invoked lambda.** `[] { ... }()` defines a lambda and calls it at once. It is a way to
  initialise a constant with a computation that needs a loop. Since the variable is `constexpr`, the call happens at
  compile time.

  Over all rules the largest value is 6,222,216 (`Central<10>`, f''''), under 2^24 = 16,777,216.
- **`exact_weights<M, N, T>` (633-634)** is the concept that ties them together:
  `holds_integers<T>(largest_weight_integer<M, N>)`. It is one of `derivative`'s constraints. For `float` and wider
  it always holds. For a narrower type it removes the high-order rules from overload resolution, so they don't
  compile.

### The float warning (171-217)

**The code** (deriv.hpp, lines 180-201, 216-217):

```cpp
        template<typename T>
        constexpr bool coarse()
        {
            long long power = 1;
            for (int i = 1; i < std::numeric_limits<T>::digits; ++i) {
                power *= std::numeric_limits<T>::radix;
                if (power >= 10'000'000) return false;
            }
            return true;
        }

#ifdef NUMERIXX_NO_PRECISION_WARNING
        inline constexpr bool precision_warning = false;
#else
        inline constexpr bool precision_warning = true;
#endif

template<auto N, typename T>
concept noisy = precision_warning && static_cast<int>(N) >= 2 && detail::coarse<T>();
```

**`coarse<T>()` (180-189)** is true when the type has 7 or fewer significant decimal digits, that is, when epsilon is
above 1e-7. Epsilon is `radix^(1 - digits)`, so the test is `radix^(digits - 1) < 10^7`, computed with integers for
the same reason as above. For `float`, `digits` is 24 and `2^23 = 8,388,608 < 10^7`, so it is coarse. For `double`,
`2^52` is far above, so it isn't. It also catches decimal32 and bfloat16. The comment notes that `digits10` was not
used, because it doesn't count binary and decimal types alike.

**`precision_warning` (191-201)** is a `bool` constant: `true` normally, `false` if the macro
`NUMERIXX_NO_PRECISION_WARNING` is defined before the header is included. The comment warns that the macro must be
defined the same way in every source file of a program, best on the compiler command line. Otherwise one file would
call the deprecated twin and another the plain overload for the same arguments: two different functions for the same
call, which violates the One Definition Rule.

**`noisy<N, T>` (216-217)** is the condition the twins add: `precision_warning && N >= 2 && coarse<T>()`. The comment
above it records why: the measured median errors in float, for example 4e-4 relative for `Central<2>` f'' and 1e-5
for Ridders, and noise for `ForwardRidders` f''''.

---

## 4. Weight tables: where the formulas come from (lines 396-563)

Section B derived two formulas by hand. The library needs dozens: five central orders, six forward and six backward
orders, each for four derivative orders. Rather than type them in, which invites typos, it **generates** each table
at compile time from its list of points.

### What a table holds (405-419)

```cpp
template<std::size_t Size>
struct Table
{
    std::array<int, Size> nodes;

    std::array<int, Size> numerators;

    int denominator;

    int order;
};
```

The meaning is

```
f^(N)(x)  ~=  sum_k numerators[k] * fn(x + nodes[k] * h)  /  (denominator * h^N)
```

For example, `Central<2>` for f' has the nodes {-1, 1}, the numerators {-1, 1}, the denominator 2 and the order 2:
`(-fn(x - h) + fn(x + h)) / (2h)`.

**Why integers over one denominator rather than fractions or doubles?**

- **Integers are exact** in every real type: the weight -2/3 can't be stored exactly in binary, but -8 and 12 can.
- **One denominator means one division at the end** instead of one per weight.

### `factorial` and `table_value_too_large` (427-438)

**The code** (deriv.hpp, lines 427-438):

```cpp
constexpr long long factorial(std::size_t n)
{
    long long f = 1;
    for (std::size_t i = 2; i <= n; ++i) f *= static_cast<long long>(i);
    return f;
}

inline void table_value_too_large() {}
```

`factorial(n)` is the ordinary loop; the tables need at most `4!`.

`table_value_too_large()` is an empty, ordinary (not `constexpr`) function. The generator calls it if a value
doesn't fit 24 bits.

**C++ note: the non-constexpr call trick.** During constant evaluation, calling a function that isn't `constexpr` is
not allowed. Since the generator is `consteval`, it is *always* evaluated at compile time, so reaching that call is
a compile error that points at the call. That is how the generator reports "a weight would be inexact in float" with
nothing at run time. No current table reaches it; it guards against a future change.

### `lagrange_table(nodes, n, p)` (467-511): computing the weights

**The code** (deriv.hpp, lines 467-511):

```cpp
template<std::size_t Size>
consteval Table<Size> lagrange_table(std::array<int, Size> const &nodes, int n, int p)
{
    std::array<long long, Size> num{};
    std::array<long long, Size> den{};
    long long common = 1;
    for (std::size_t k = 0; k < Size; ++k) {
        // poly = prod_{j != k} (t - n_j), coefficients from t^0 up, built one factor at a time;
        // q = prod_{j != k} (n_k - n_j), nonzero for distinct nodes.
        std::array<long long, Size> poly{};
        poly[0] = 1;
        std::size_t degree = 0;
        long long q = 1;
        for (std::size_t j = 0; j < Size; ++j) {
            if (j == k) continue;
            ++degree;
            for (std::size_t i = degree; i > 0; --i) poly[i] = poly[i - 1] - nodes[j] * poly[i];
            poly[0] = -nodes[j] * poly[0];
            q *= nodes[k] - nodes[j];
        }
        long long w = detail::factorial(static_cast<std::size_t>(n)) * poly[static_cast<std::size_t>(n)];
        long long const g = std::gcd(w, q);
        w /= g;
        q /= g;
        if (q < 0) {
            w = -w;
            q = -q;
        }
        num[k] = w;
        den[k] = q;
        common = std::lcm(common, q);
    }
    constexpr long long limit = 1LL << 24;
    if (common >= limit) detail::table_value_too_large();
    Table<Size> t{};
    for (std::size_t k = 0; k < Size; ++k) {
        long long const v = num[k] * (common / den[k]); // exact: den[k] divides common
        if (v >= limit || v <= -limit) detail::table_value_too_large();
        t.nodes[k] = nodes[k];
        t.numerators[k] = static_cast<int>(v);
    }
    t.denominator = static_cast<int>(common);
    t.order = p;
    return t;
}
```

**What it computes.** The weight of node k is the n-th derivative at 0 of the Lagrange polynomial of that node (the book
derives it):

```
w_k = n! * (coefficient of t^n in prod_{j != k} (t - n_j))  /  prod_{j != k} (n_k - n_j)
```

The code computes this exactly, in integers: the numerator polynomial, the denominator product, then the reduced
fraction.

**The code, for each node `k`:**

1. **Build the numerator polynomial.** It starts from `poly = 1` (`poly[0] = 1`, degree 0) and multiplies by
   `(t - n_j)` for every `j != k`. The coefficients are stored from `t^0` upwards. Multiplying a polynomial by
   `(t - a)` shifts every coefficient up one place (the `t` part) and subtracts `a` times the old coefficient (the
   `-a` part):

   ```cpp
   for (std::size_t i = degree; i > 0; --i) poly[i] = poly[i - 1] - nodes[j] * poly[i];
   poly[0] = -nodes[j] * poly[0];
   ```

   The loop runs from the top down so that each `poly[i - 1]` is still the old value when it is read.
2. **Build the denominator.** `q` multiplies up `prod (n_k - n_j)` in the same loop. It is never 0, because the nodes
   are distinct.
3. **Form and reduce the weight.** `w = n! * poly[n]`. The fraction `w / q` is reduced by their greatest common
   divisor, and the sign is moved to the numerator so that the denominator is positive.

After all nodes, the weights are put over a common denominator. `common` is the least common multiple of the reduced
denominators, and each numerator becomes `num[k] * (common / den[k])`. This is exact, because `den[k]` divides
`common`. Each result is checked against 2^24 (see above), and the table is filled in.

**Worked example, as in the comment at 450-452: `Central<4>` for f', nodes -2, -1, 1, 2, n = 1.** Take node `k`
= -1, so the other nodes are -2, 1 and 2.

- `poly` starts as `1`.
- Times `(t + 2)`: `t + 2`.
- Times `(t - 1)`: `t^2 + t - 2`.
- Times `(t - 2)`: `t^3 - t^2 - 4t + 4`. The coefficient of `t^1` is -4.
- `q = (-1 - (-2)) * (-1 - 1) * (-1 - 2) = 1 * (-2) * (-3) = 6`.
- `w = 1! * -4 = -4`, and `-4 / 6` reduces to `-2 / 3`.

Doing the same for the other nodes gives the weights 1/12, -2/3, 2/3, -1/12. Their lcm is 12, so the numerators are
{1, -8, 8, -1} and the denominator is 12. That is the textbook formula
`(f(x - 2h) - 8 f(x - h) + 8 f(x + h) - f(x + 2h)) / (12 h)`.

**The comment's note on sizes.** The largest intermediate value is `12!`, for `Central<10>` and f'''', which fits
easily in `long long`.

**C++ note: `consteval`.** A `consteval` function can only run at compile time; calling it with run-time arguments is
an error. That fits here: tables are always fixed by template arguments, and the run-time code only ever reads the
finished integers.

### `make_table<N>(Tag{})` (521-563): which nodes each family uses

**The code** (deriv.hpp, lines 521-563):

```cpp
template<int N, int P>
consteval Table<std::size_t{ P + N - 1 }> make_table(Central<P>)
{
    constexpr int count = P + N - 1;
    constexpr int m = count / 2; // count is even for odd N (P is even), odd for even N
    std::array<int, std::size_t{ count }> nodes{};
    std::size_t i = 0;
    for (int k = -m; k <= m; ++k)
        if (k != 0 || N % 2 == 0) nodes[i++] = k;
    return detail::lagrange_table(nodes, N, P);
}

template<int N, int P>
consteval Table<std::size_t{ P + N }> make_table(Forward<P>)
{
    std::array<int, std::size_t{ P + N }> nodes{};
    for (std::size_t i = 0; i < nodes.size(); ++i) nodes[i] = static_cast<int>(i);
    return detail::lagrange_table(nodes, N, P);
}

template<int N, int P>
consteval Table<std::size_t{ P + N }> make_table(Backward<P>)
{
    std::array<int, std::size_t{ P + N }> nodes{};
    for (std::size_t i = 0; i < nodes.size(); ++i) nodes[i] = static_cast<int>(i) - (P + N - 1);
    return detail::lagrange_table(nodes, N, P);
}
```

Three overloads choose the nodes for each family, then call `lagrange_table`.

**C++ note: tag dispatch.** A caller writes `make_table<N>(S{})`: it creates an empty object of the tag type and
passes it. Overload resolution picks the overload whose parameter type matches (`Central<P>`, `Forward<P>` or
`Backward<P>`) and deduces `P` from it. The tag object itself is never used. This is how generic code such as
`make_table<N>(detail::base<M>{})` gets the right table for any method.

**`Central<P>` (521-531)** uses `P + N - 1` nodes, symmetric around 0. For odd N, node 0 is left out (an odd
derivative gives it weight 0 anyway); for even N it is included. The code walks `k` from `-m` to `m` with
`m = count / 2` and skips 0 for odd N:

| Rule                | count | nodes        | numerators / denominator |
|---------------------|-------|--------------|--------------------------|
| `Central<2>`, f'    | 2     | -1, 1        | -1, 1 / 2                |
| `Central<2>`, f''   | 3     | -1, 0, 1     | 1, -2, 1 / 1             |
| `Central<2>`, f'''  | 4     | -2, -1, 1, 2 | -1, 2, -2, 1 / 2         |
| `Central<2>`, f'''' | 5     | -2 ... 2     | 1, -4, 6, -4, 1 / 1      |
| `Central<4>`, f'    | 4     | -2, -1, 1, 2 | 1, -8, 8, -1 / 12        |

**`Forward<P>` (540-546)** uses the nodes `0, 1, ..., P + N - 1`: `P + N` points, one more than a central rule (symmetry
saves a central rule one point), and one of
them is `x` itself. `Forward<1>` gives the classic forward differences: {-1, 1}, {1, -2, 1}, {-1, 3, -3, 1},
{1, -4, 6, -4, 1}, each over 1.

**`Backward<P>` (557-563)** uses the nodes `-(P + N - 1), ..., 0`. No special mirroring code is needed: the same
generator, given the negative nodes, produces the right weights automatically. As the comment notes, they come out
as `(-1)^N` times the forward weights in reverse.

---

## 5. Default steps (lines 565-600, 1248-1268, 1647-1683; `math.hpp:138`)

**The code** (deriv.hpp, lines 574-576, 598-600 and 1669-1683; the divisors, lines 1248-1268, are shown in section 9):

```cpp
template<real T>
constexpr T scale(T const &x)
{ return math::abs(x) < T(1) ? T(1) : math::abs(x); }

template<int Exponent, real T>
constexpr T stencil_step(T const &x)
{ return math::root_epsilon<Exponent, T>() * detail::scale(x); }

template<typename M = Central<2>, auto N = 1, real T>
requires detail::method<M> && detail::valid_order<N>
[[nodiscard]] constexpr T default_step(T const &x)
{
    constexpr int n = static_cast<int>(N);
    if constexpr (std::same_as<M, Ridders>) {
        constexpr int divisor = detail::ridders_divisors[static_cast<std::size_t>(n - 1)];
        return T(detail::scale(x) / T(divisor));
    } else if constexpr (detail::extrapolation<M>) {
        return T(detail::scale(x) / T(detail::one_sided_divisor));
    } else {
        constexpr int exponent = detail::make_table<n>(M{}).order + n;
        return detail::stencil_step<exponent>(x);
    }
}
```

These functions compute the default steps; the book explains how they were chosen.

**`scale(x)` (574-576) returns max (|x|, 1).** The default step is proportional to it, which makes the step relative to
`x` for large `|x|` (at `x = 1e6` a step of 6e-6 would be below the spacing of the doubles near `x`) and absolute
near 0 (at `x = 1e-20` a relative step would be absurdly small). It encodes the assumption that `fn` varies on a
scale of about `max(|x|, 1)`. When that is false, the user should pass a step.

**`stencil_step<P+N>(x)` (598-600) returns eps^ (1/ (P+N)) times `scale(x)`,** the step that balances truncation
against rounding when `fn` varies on that scale, without the constant factors; the comment at 579-586 records what
dropping them costs. The exponent `P + N` is a template parameter, because `root_epsilon` takes it as one. In double
at `x = 1` this gives 6.06e-6 for `Central<2>` f' (eps^ (1/3)), 2^-13 for its f'' (eps^ (1/4)), 7.4e-4 for
`Central<4>` f' (eps^ (1/5)) and 1.49e-8 for `Forward<1>` f' (eps^ (1/2)).

**`math::root_epsilon<N, T>()` (`math.hpp:138-180`) computes `eps^(1/N)`.** It can't call `std::pow`, which isn't
`constexpr` and doesn't exist for every `real` type, so it uses + - * / only, in two steps.

1. **Scale epsilon into (radix^-N, 1].** It multiplies eps by `radix^N` as long as the result stays at most 1, and
   counts the factors in `scale`. Multiplying by a power of the radix only changes the exponent, so this is exact.
   For double and N = 3, `2^-52` becomes `scaled = 0.5` after 17 multiplications by 8, with `scale = 2^17`. Then
   `eps^(1/3) = 0.5^(1/3) / 2^17`.
2. **Newton's iteration for the cube root (in general the N-th root) of `scaled`,** starting from 1. Each step is
   `y <- y + (scaled / y^(N-1) - y) / N`. It starts above the root and decreases, and stops when it no longer
   decreases: by then it has reached the root to within rounding. The scaling keeps the root between `1/radix` and
   1, so only a few iterations are needed.

The comments prove that the result is within an ulp (a unit in the last place), and explain why the correction is
written as `y + (...)/N` rather than the textbook `((N - 1) y + scaled / y^(N-1)) / N`: that form rounds a larger
sum and could stop 1.8 ulps above the root.

**The code** (math.hpp, lines 138-180):

```cpp
template<int N, real T>
constexpr T root_epsilon()
{
    static_assert(N >= 2);
    T const radix = static_cast<T>(std::numeric_limits<T>::radix);

    // Multiplying by a power of the radix changes only the exponent, so scaled and scale stay exact, and eps =
    // scaled / scale^N gives eps^(1/N) = scaled^(1/N) / scale. For double and N = 3, 2^-52 becomes scaled = 0.5
    // with scale = 2^17. Each step tries scaled * radix^N one factor of radix at a time and stops as soon as
    // the value passes 1, so no intermediate exceeds radix: forming radix^N itself would overflow for large N
    // (2^128 for float), which constant evaluation rejects. For such N no step is taken, and scaled stays eps.
    T scaled = std::numeric_limits<T>::epsilon();
    T scale = T(1);
    while (true) {
        T trial = scaled;
        for (int i = 0; i < N && trial <= T(1); ++i) trial = trial * radix;
        if (!(trial <= T(1))) break;
        scaled = trial;
        scale = scale * radix;
    }

    // Newton's iteration for y^N = scaled: y <- y + (scaled / y^(N-1) - y) / N. From y = 1, at or above the
    // root since scaled <= 1, every iterate stays above the root (by the inequality of arithmetic and geometric
    // means) and decreases; in floating point it stops decreasing once it reaches the root to within rounding.
    // The scaling put the root in (1/radix, 1], so this takes a few steps; started from 1 against eps itself,
    // it would take dozens. y^(N-1) cannot underflow: if eps was scaled, then radix^N <= 1/eps and y > 1/radix,
    // so y^(N-1) > radix^(1-N) >= radix eps; otherwise scaled = eps and y^(N-1) >= eps^((N-1)/N) >= eps.
    //
    // The update is written as a correction to y. Near the root scaled / y^(N-1) - y is exact (the operands are
    // within a factor 2), and the rounding errors of scaled / y^(N-1), up to about N/2 ulps from the N - 1
    // products, are divided by N, so the result is within an ulp: at most 0.58 ulps for float and double, N = 2
    // ... 5000, against 60-digit roots. The textbook form ((N - 1) y + scaled / y^(N-1)) / N rounds a sum of
    // size N y, worth up to an ulp of y, so its stopping test could fire 1.8 ulps above the root.
    T y = T(1);
    while (true) {
        T y_n1 = T(1);
        for (int i = 1; i < N; ++i) y_n1 = y_n1 * y;
        T const next = T(y + T(scaled / y_n1 - y) / T(N));
        if (!(next < y)) break;
        y = next;
    }
    return y / scale;
}
```

**Ridders' initial step (1258).** `ridders_divisors = {32, 4, 4, 4}`, so the initial step is `scale(x) / 32` for f'
and `scale(x) / 4` for f'' to f''''. This is only the *starting* step, since the method halves it level by level.
The comment records the prototype measurements behind these numbers. For f', `s/2` was fooled by `sin(20x)` and
`s/128` lost a digit. For higher orders a larger start pays, because the rounding error grows like `1/h^N`. The
divisors are powers of two, so `x + k h` and the halvings are as exact as they can be.

**The one-sided initial step (1268).** `one_sided_divisor = 32`, for every order, tuned in Phase 5 (the comment has
the numbers).

**The public `default_step<M, N>(x)` (1669-1683)** chooses one of these with `if constexpr`. For a stencil it reads
the accuracy order from the table, `make_table<n>(M{}).order`, so the exponent `P + N` comes from the same place as
the rule's weights and can't disagree with them.

---

## 6. Overflow-safe arithmetic (lines 636-840)

Section E explained why: in constant evaluation an overflow or a NaN is a compile error, so the code must find out
whether an operation would overflow *without performing it*. This section is a small toolkit for that. Each helper
is short, but each one exists because the obvious version failed somewhere.

**Two words used throughout.** `max` is the largest finite value of `T`, `std::numeric_limits<T>::max()`, about
1.8e308 for double. **Saturating** means "if the true result would exceed `max`, return `max` instead". The
saturating helpers are used only for *rounding floors* (error estimates), where `max` reads as "huge or unknown". The
*values* of derivatives are never saturated: they get `non_finite` instead.

### `fits(x, h, q)` (651-656): can the points and the divisor be formed?

```cpp
template<real T>
constexpr bool fits(T const &x, T const &h, int q)
{
    T const largest = (std::numeric_limits<T>::max)();
    return h <= largest / T(2 * q) && math::abs(x) <= largest - T(q) * h;
}
```

A rule evaluates `fn` at `x + k h` for nodes up to `K` in magnitude, and divides by about `denominator * h`. Both must
be finite. With `q = max(2K, denominator)` (computed by `reach()`, section 7):

- **`h <= max / (2q)`** keeps `q h`, and with it every `k h` and the divisor, at most `max / 2`;
- **`|x| <= max - q h`** keeps every point `x + k h` at least `K h` below `max`.

The comment explains why the margin is `2K` and not just `K`. `max - q h` is itself rounded, and with no margin a
point could round *up* to infinity. The check can't overflow itself: it only divides `max`, multiplies `q` by an `h`
already known to be small, and subtracts from `max`. As a bonus, it rejects a NaN or infinite `x`.

### `sum_fits(a, b)` (670-676): is `a + b` finite?

```cpp
template<real T>
constexpr bool sum_fits(T const &a, T const &b)
{
    T const radix = static_cast<T>(std::numeric_limits<T>::radix);
    T const largest = (std::numeric_limits<T>::max)();
    return math::abs(T(a / radix + b / radix)) <= T(largest / radix);
}
```

Two finite numbers can have a sum beyond `max`, for example `1e308 + 1e308`, and computing it would overflow, which
is exactly what must be avoided. The trick: divide both by the radix (2 for binary types) first. Dividing by 2 only
lowers the exponent, so it is exact, and now `a/2 + b/2` can't overflow, since each half is at most `max/2`. Then
`a + b > max` exactly when `a/2 + b/2 > max/2`. Subtraction is the same test with `-b`.

### `distance(a, b)` (686-691): `|a - b|`, saturated

**The code** (deriv.hpp, lines 686-691):

```cpp
template<real T>
constexpr T distance(T const &a, T const &b)
{
    if (!detail::sum_fits(a, T(T(0) - b))) return (std::numeric_limits<T>::max)();
    return math::abs(T(a - b));
}
```

`|a - b|` can overflow when `a` and `b` have opposite signs (`1e308 - (-1e308)`). The function checks with `sum_fits`
and returns `max` if it would overflow. Ridders uses it to measure the change between tableau entries.

### `saturating_quotient(a, b)` (702-708) and `quotient_fits(a, b)` (721-726): division

**The code** (deriv.hpp, lines 702-708, 721-726):

```cpp
template<real T>
constexpr T saturating_quotient(T const &a, T const &b)
{
    T const largest = (std::numeric_limits<T>::max)();
    if (T(a / largest) >= T(b / T(2))) return largest;
    return a / b;
}

template<real T>
constexpr bool quotient_fits(T const &a, T const &b)
{
    T const largest = (std::numeric_limits<T>::max)();
    return T(math::abs(a) / largest) < T(b / T(2));
}
```

A large value divided by a tiny step can overflow (`1e300 / 1e-300`). Both helpers decide by comparing `a / max`
with `b / 2`. Both of those divisions only make numbers smaller, so neither can overflow.

- `saturating_quotient(a, b)` returns `max` when `a / b` would be too large, otherwise `a / b`. It is used for
  floors.
- `quotient_fits(a, b)` just answers yes or no, conservatively: it also says no for quotients between `max / 2` and
  `max`. It is used for the intermediate quotients of the second difference.

### `saturating_sum(a, b)` (736-741)

**The code** (deriv.hpp, lines 736-741):

```cpp
template<real T>
constexpr T saturating_sum(T const &a, T const &b)
{
    if (!detail::sum_fits(a, b)) return (std::numeric_limits<T>::max)();
    return T(a + b);
}
```

`a + b` for non-negative `a` and `b`, saturated, using `sum_fits`.

### `product_fits(a, b)` (758-767) and `saturating_product(a, b)` (777-782): multiplication

**The code** (deriv.hpp, lines 758-767, 777-782):

```cpp
template<real T>
constexpr bool product_fits(T const &a, T const &b)
{
    T const radix = static_cast<T>(std::numeric_limits<T>::radix);
    T const largest = (std::numeric_limits<T>::max)();
    T const q = largest / b;
    if (a < q) return true;
    if (a > q) return false;
    return T(T(q / radix) * b) <= T(largest / radix);
}

template<real T>
constexpr T saturating_product(T const &a, T const &b)
{
    if (b > T(1) && !detail::product_fits(a, b)) return (std::numeric_limits<T>::max)();
    return T(a * b);
}
```

Is `a * b <= max`, for `b >= 1`? The natural test is to compare `a` with `q = max / b`. But `q` is rounded, and the
comment records two earlier versions that were each wrong in one direction:

- `a >= q` (reject) wrongly rejected `max * 1`;
- `a > q` (reject) wrongly accepted `6 * fl(max / 6)`, which rounds up to infinity in double.

The current version reasons as follows:

- If `a < q`, the product fits, even if `q` was rounded up: the value just below `q` is at most the exact `max / b`.
- If `a > q`, it doesn't fit.
- Only `a == q` is undecided. Then it computes `(q / radix) * b` and compares it with `max / radix`. The value is
  about `max / radix`, so it can't overflow, and the comparison is exact up to the product's own rounding.

`saturating_product` uses this to return `max` or the product.

### `value_rounding(f)` (795-802): how wrong is one value of `fn`?

```cpp
template<real T>
constexpr T value_rounding(T const &f)
{
    T const e = std::numeric_limits<T>::epsilon() * math::abs(f);
    T const tiny = T(std::numeric_limits<T>::denorm_min());
    if (f != T(0) && e < tiny) return tiny;
    return e;
}
```

This is the basic unit of every rounding floor: a value `f` of `fn` is assumed correct to about `eps |f|`. There is
one refinement. Below the normal range, around 1e-308 in double, numbers are "subnormal" and their spacing no longer
shrinks with `|f|`: it stays at `denorm_min`, about 5e-324. So the error of a nonzero value is at least
`denorm_min`. The comment records the case that prompted this. Without it, a `fn` with subnormal values got a floor
of exactly 0, and Ridders reported a result that was 192 `denorm_min` off with an error estimate of 0.

### `divide_by_powers<N, Saturating>(a, dh, h)` (823-840): dividing by `h^N` safely

**The code** (deriv.hpp, lines 823-840):

```cpp
template<int N, bool Saturating, real T>
constexpr T divide_by_powers(T const &a, T const &dh, T const &h)
{
    auto const divide = [](T const &p, T const &q) -> T {
        if constexpr (Saturating)
            return detail::saturating_quotient(p, q);
        else
            return T(p / q);
    };
    T v = a;
    if (dh > T(1) && h < T(1)) {
        for (int i = 1; i < N; ++i) v = divide(v, h);
        return divide(v, dh);
    }
    v = divide(v, dh);
    for (int i = 1; i < N; ++i) v = divide(v, h);
    return v;
}
```

Every rule ends by dividing a weighted sum by `denominator * h^N`. The obvious code, `a / (denominator * pow(h, N))`,
has a problem: `h^N` can underflow to 0. For instance, `h^4` is 0 in double for `h` below about 1e-77, while the
quotient itself is perfectly representable. So the function never forms `h^N`. With `dh = denominator * h` it
computes `a / dh`, then divides by `h` another `N - 1` times.

**The order of the divisions matters too.** If `dh > 1` and `h < 1`, dividing by `dh` first makes the value smaller
before the divisions by `h` make it larger again, and that first quotient can underflow to 0. The comment records a
real case: `Central<10>` for f'''' with a tiny step returned 0 for a true result of 2.6e-308. So in that case the
divisions by `h` come first and `dh` last. The intermediates then exceed the result by at most the factor `dh`,
which can only overflow spuriously for a result within that factor of `max`, and that is reported as `non_finite`
rather than as a silent wrong 0.

The template flag `Saturating` chooses the division: `saturating_quotient` for floors, plain `/` for values. A value
is checked with `isfinite` afterwards.

---

## 7. Building blocks: differences and their rounding (lines 842-1147)

These functions compute the parts that the two engines (sections 8 and 9) are made of. Each one evaluates `fn`, or
takes values already evaluated, checks everything before computing, and returns either a result or `non_finite`.
Several of them also return what Ridders needs to estimate the rounding error.

### First differences (849-931)

**The code** (deriv.hpp, lines 849-863, 875-880, 893-904, 921-931):

```cpp
template<real T>
struct Difference
{
    T value;

    T f_lo;

    T f_hi;

    T dx;
};

template<real T>
constexpr T rounding_floor(Difference<T> const &d)
{
    return detail::saturating_quotient(
        T(detail::value_rounding(d.f_lo) + detail::value_rounding(d.f_hi)), d.dx);
}

template<real T>
constexpr std::expected<Difference<T>, error> difference_of(T const &f_lo, T const &f_hi, T const &dx)
{
    // Checked before subtracting, so neither inf - inf nor an overflowing difference is formed: constant
    // evaluation rejects arithmetic that produces a NaN (and on GCC an overflow), so the failure would be a
    // compile error instead of an error value.
    if (!math::isfinite(f_lo) || !math::isfinite(f_hi)) return std::unexpected(error::non_finite);
    if (!detail::sum_fits(f_hi, T(T(0) - f_lo))) return std::unexpected(error::non_finite);
    T const d = (f_hi - f_lo) / dx;
    if (!math::isfinite(d)) return std::unexpected(error::non_finite); // the quotient overflowed
    return Difference<T>{ d, f_lo, f_hi, dx };
}

template<real T, typename F>
constexpr std::expected<Difference<T>, error> difference(F &fn, T const &x_lo, T const &x_hi)
{
    T const dx = x_hi - x_lo;
    if (dx == T(0)) return std::unexpected(error::non_finite); // h is below the resolution of x
    // fn may return an expression template, and every intermediate is a T const, never auto: an unevaluated
    // expression would hold references to its operands, which can dangle.
    T const f_lo = static_cast<T>(std::invoke(fn, x_lo));
    T const f_hi = static_cast<T>(std::invoke(fn, x_hi));
    return detail::difference_of(f_lo, f_hi, dx);
}
```

**`Difference<T>` (849-863)** holds the result of `(f_hi - f_lo) / dx` and the three inputs it came from. The
stencils only use `.value`; Ridders also needs `f_lo`, `f_hi` and `dx` for its rounding floor.

**`difference_of(f_lo, f_hi, dx)` (893-904)** does the arithmetic, in a carefully checked order:

1. both values must be finite: `fn` may have returned inf or NaN;
2. `f_hi - f_lo` must fit (`sum_fits`): two huge values of opposite sign;
3. only now form `(f_hi - f_lo) / dx`;
4. the quotient must be finite: a tiny `dx`.

The comment at 892-894 explains why the order matters: if the check came after the subtraction, `inf - inf` would
already have produced a NaN, which in constant evaluation is a compile error rather than an error value. It is a
separate function from `difference` because the forward f' level of Ridders already has `fn(x)` and needs only this
arithmetic.

**`difference(fn, x_lo, x_hi)` (921-931)** evaluates `fn` at both points and calls `difference_of`. Two choices here
are deliberate.

- **It divides by the distance between the points as actually evaluated, `x_hi - x_lo`, not by the nominal `2h`.**
  The computer can't represent most values of `x + h`; it stores the nearest double. So the point `fn` actually
  receives is slightly off, and the true spacing of the two points differs from `2h`. The comment gives the size: at
  `x = 1`, `h = 1e-5`, the spacing can differ from `2h` by about 1e-11 relative, which is as large as the error the
  rule is aiming for. Dividing by the true spacing makes this error disappear for a two-point rule: the
  rule is then the exact slope of the line through the two points actually evaluated.
- **The values are stored as `T const f_lo = static_cast<T>(std::invoke(fn, x_lo));`.**
    - `std::invoke` calls `fn` whether it is a function, a lambda or a member function pointer.
  - `static_cast<T>` converts the result, which may be an expression template (section B), into a real `T` at once.
    - The comment at 922-923 makes the `auto` point: an unevaluated expression holding references can dangle.

If the two points round to the same number (`dx == 0`), the step is below the resolution of `x`, and the function
returns `non_finite` before calling `fn`.

**`rounding_floor(d)` (875-880)** estimates how much of `d.value` is rounding noise: each value is off by about
`eps |f|` (`value_rounding`), and the difference divides that by `dx`, so

```
floor = (eps |f_lo| + eps |f_hi|) / dx
```

with saturation in case `dx` is tiny. Ridders uses this "floor" so that it never claims an error smaller than
rounding can explain.

### Second differences (938-1044)

**The code** (deriv.hpp, lines 938-955, 977-997, 1013-1022, 1037-1044):

```cpp
template<real T>
struct SecondDifference
{
    T value;

    T f_lo;

    T f_hi;

    T h_lo;

    T h_hi;
};

template<real T>
constexpr std::expected<SecondDifference<T>, error>
    second_difference_of(T const &f_lo, T const &f_mid, T const &f_hi, T const &h_lo, T const &h_hi)
{
    // Every difference is checked before it is formed, as in difference_of(): two first differences that
    // overflow with the same sign would otherwise give inf - inf.
    if (!math::isfinite(f_lo) || !math::isfinite(f_mid) || !math::isfinite(f_hi))
        return std::unexpected(error::non_finite);
    if (!detail::sum_fits(f_hi, T(T(0) - f_mid)) || !detail::sum_fits(f_mid, T(T(0) - f_lo)))
        return std::unexpected(error::non_finite);
    T const up = T(f_hi - f_mid);
    T const down = T(f_mid - f_lo);
    if (!detail::quotient_fits(up, h_hi) || !detail::quotient_fits(down, h_lo))
        return std::unexpected(error::non_finite);
    T const d_hi = up / h_hi;
    T const d_lo = down / h_lo;
    if (!detail::sum_fits(d_hi, T(T(0) - d_lo))) return std::unexpected(error::non_finite);
    T const d = T(d_hi - d_lo) / T(T(h_hi + h_lo) / T(2));
    if (!math::isfinite(d)) return std::unexpected(error::non_finite); // the quotient overflowed
    return SecondDifference<T>{ d, f_lo, f_hi, h_lo, h_hi };
}

template<real T, typename F>
constexpr std::expected<SecondDifference<T>, error>
    second_difference(F &fn, T const &x, T const &f0, T const &x_lo, T const &x_hi)
{
    T const h_lo = x - x_lo;
    T const h_hi = x_hi - x;
    T const f_lo = static_cast<T>(std::invoke(fn, x_lo));
    T const f_hi = static_cast<T>(std::invoke(fn, x_hi));
    return detail::second_difference_of(f_lo, f0, f_hi, h_lo, h_hi);
}

template<real T>
constexpr T second_floor(SecondDifference<T> const &d, T const &f_mid)
{
    T const e0 = detail::value_rounding(f_mid);
    T const hi = detail::saturating_quotient(T(detail::value_rounding(d.f_hi) + e0), d.h_hi);
    T const lo = detail::saturating_quotient(T(e0 + detail::value_rounding(d.f_lo)), d.h_lo);
    return detail::saturating_quotient(detail::saturating_sum(hi, lo), T(T(d.h_hi + d.h_lo) / T(2)));
}
```

**`second_difference_of(f_lo, f_mid, f_hi, h_lo, h_hi)` (977-997)** computes f'' from three points that need not be
evenly spaced:

```
( (f_hi - f_mid) / h_hi  -  (f_mid - f_lo) / h_lo )  /  ( (h_hi + h_lo) / 2 )
```

**What the formula means.** The two inner quotients are the slopes on the right and on the left. Their difference,
divided by the distance between the midpoints of the two intervals, is the rate of change of the slope, which is f''.
With `h_lo = h_hi = h` it becomes the textbook `(f_hi - 2 f_mid + f_lo) / h^2`.

**Why allow uneven offsets?** For the same reason as above: the evaluated points `x - h` and `x + h` are rounded, so
the real offsets `h_lo` and `h_hi` usually differ slightly from `h` and from each other. Using the real offsets makes
the formula exact for quadratics, whatever the rounding of the points.

**Why the offsets are exact.** By Sterbenz's lemma, the difference of two floating-point numbers within a factor of 2
of each other is exact. For `x_hi = fl(x + h)` with `0 < h <= |x|`, `x_hi` and `x` are that close, so
`h_hi = x_hi - x` has no rounding. The comment states the same conditions.

**The checks before every step.** Two first differences that each overflow with the same sign would give
`inf - inf`. So the function checks:

1. all three values finite;
2. both differences fit (`sum_fits`);
3. both inner quotients fit (`quotient_fits`);
4. their difference fits.

Only then does it divide by the half-sum of the offsets, and it checks that result too. `h^2` is never formed: in
double it underflows for `h` below about 1.5e-154.

**`second_difference(fn, x, f0, x_lo, x_hi)` (1013-1022)** computes the real offsets `x - x_lo` and `x_hi - x`,
evaluates the two outer points, and takes `f0 = fn(x)` from the caller, who has it already. The comment to the
previous function records that in the prototype, using the nominal step instead of the real offsets made the worst
case for float 8.7 times the error estimate, against 1.4.

**`second_floor(d, f_mid)` (1037-1044)** propagates each value's rounding through the same formula, so it is the
rounding floor of a second difference:

```
( (eps|f_hi| + eps|f_mid|) / h_hi  +  (eps|f_mid| + eps|f_lo|) / h_lo )  /  ( (h_hi + h_lo) / 2 )
```

It saturates at every step, because each step can overflow on its own. The comment gives one example for each case:
`fn = 1e300` with `h = 1e-300` overflows the inner division, while `fn = 1` with `h = 1e-170` overflows only the last.

### Weighted sums (1051-1117): the general case

**The code** (deriv.hpp, lines 1051-1065, 1088-1117):

```cpp
template<real T>
struct WeightedSum
{
    T value;

    T magnitude;

    T f_minus;

    T f_plus;
};

template<bool Magnitude, std::size_t Size, real T, typename F>
constexpr std::expected<WeightedSum<T>, error>
    weighted_sum(F &fn, Table<Size> const &t, T const &x, T const &h, std::optional<T> const &f0)
{
    T sum = T(0);
    T magnitude = T(0);
    T f_minus = T(0);
    T f_plus = T(0);
    for (std::size_t k = 0; k < Size; ++k) {
        int const node = t.nodes[k];
        int const c = t.numerators[k];
        T fk = T(0);
        if (node == 0 && f0) {
            fk = *f0;
        } else {
            T const xk = node == 0 ? x : T(x + T(node) * h); // a T const lvalue, as for two nodes
            fk = static_cast<T>(std::invoke(fn, xk));
        }
        if (!math::isfinite(fk)) return std::unexpected(error::non_finite);
        if (node == -1) f_minus = fk;
        if (node == 1) f_plus = fk;
        T const size = T(c < 0 ? -c : c);
        if (c != 0 && !detail::product_fits(math::abs(fk), size)) return std::unexpected(error::non_finite);
        T const term = T(T(c) * fk);
        if (!detail::sum_fits(sum, term)) return std::unexpected(error::non_finite);
        sum = T(sum + term);
        if constexpr (Magnitude) magnitude = T(magnitude + size * detail::value_rounding(fk));
    }
    return WeightedSum<T>{ sum, magnitude, f_minus, f_plus };
}
```

Rules with more than three points use their table directly.

**`WeightedSum<T>` (1051-1065)** holds four things:

- the sum itself;
- its "magnitude", the sum of each term's rounding, for Ridders' floor;
- the values at nodes -1 and +1, if the rule has them. Ridders uses these to estimate `f'` (section 9).

**`weighted_sum<Magnitude>(fn, table, x, h, f0)` (1088-1117)** loops over the nodes. For each:

1. **Get the value `fk`.** If the node is 0 and the caller passed `f0` (an `std::optional`), use it: Ridders
   evaluates `fn(x)` once and reuses it for every level. Otherwise form the point `x + node * h` as a named `T const`
   (`x` itself for node 0) and evaluate `fn` there.
2. **Check `fk`.** It must be finite.
3. **Remember the neighbours.** Record `fk` if the node is -1 or +1.
4. **Add the term.** Check that `|fk| * |c|` fits (`product_fits`), form the term `c * fk`, check that the partial sum
   plus the term fits (`sum_fits`), and add.
5. **Accumulate the rounding, if requested.** If `Magnitude` is true, add `|c| * eps|fk|` to the magnitude.

The doc comment records the case that led to this level of checking. A constant function `fn = 1e308` under
`Central<4>` (numerators 1, -8, 8, -1) produced the term `-8e308`, which is `-inf`, and then `+8e308`, which is `+inf`,
and `-inf + inf` is NaN, a compile error in a `static_assert`. With the checks, it is `non_finite`.

`Magnitude` is a template parameter, not a run-time flag, so the stencils, which pass `false`, don't pay for the
extra arithmetic: `if constexpr` removes it.

### `largest_node` and `reach` (1126-1147)

**The code** (deriv.hpp, lines 1126-1147):

```cpp
template<std::size_t Size>
constexpr int largest_node(Table<Size> const &t)
{
    int const lo = t.nodes[0];
    int const hi = t.nodes[Size - 1];
    return -lo > hi ? -lo : hi;
}

template<std::size_t Size>
constexpr int reach(Table<Size> const &t)
{
    int const k = 2 * detail::largest_node(t);
    return k > t.denominator ? k : t.denominator;
}
```

- **`largest_node(t)`** returns K, the largest node in absolute value. Every point the rule uses lies within `K h` of
  `x`.
- **`reach(t)`** returns `q = max(2K, denominator)`, the value `fits()` needs.

For `Central<2>` that is 2, 2, 4, 4 for f' to f''''; for `Forward<1>` it is `2N`.

---

## 8. `stencil_derivative`: the fixed-step methods (lines 1149-1222)

**The code** (deriv.hpp, lines 1166-1222), explained below:

```cpp
template<typename S, int N, real T, typename F>
constexpr std::expected<T, error> stencil_derivative(F &fn, T const &x, T const &h)
{
    constexpr auto table = detail::make_table<N>(S{});
    constexpr std::size_t size = table.nodes.size();
    constexpr int lo = table.nodes[0];
    constexpr int hi = table.nodes[size - 1];
    if (!detail::fits(x, h, detail::reach(table))) return std::unexpected(error::non_finite);

    if constexpr (size == 2) {
        // With two nodes (f' only), the weights are -1 and +1 over hi - lo, so the difference is the whole
        // formula.
        auto const point = [&x, &h](int k) -> T {
            if (k == 0) return x;
            return T(x + T(k) * h);
        };
        auto const d = detail::difference(fn, point(lo), point(hi));
        if (!d) return std::unexpected(d.error());
        return d->value;
    } else {
        // h is below the resolution of x. Both sides are checked: at a power of the radix the spacing differs
        // on the two sides of x, so h can move x one way and not the other (at x = -1, h = 0x1.8p-54 moves x
        // up but not down), which would leave Backward and Central rules with coinciding points and a wrong
        // result.
        if (T(x + h) == x || T(x - h) == x) return std::unexpected(error::non_finite);
        if constexpr (N == 2 && std::same_as<S, Central<2>>) {
            // The three-point f'' from the actual offsets, as the two-node f' rules use the actual distance.
            T const f0 = static_cast<T>(std::invoke(fn, x));
            if (!math::isfinite(f0)) return std::unexpected(error::non_finite);
            auto const d = detail::second_difference(fn, x, f0, T(x - h), T(x + h));
            if (!d) return std::unexpected(d.error());
            return d->value;
        } else {
            // With more nodes, dividing by the outer-node distance would cancel the outer-node rounding only
            // for two-node rules and enlarge it for the others (4x for Central<4>), so the divisor is
            // denominator * h, then h N - 1 more times, never h^N (h^4 underflows below 1.2e-77 in double):
            // with dyadic x and a power-of-two h the result is then exact for polynomials of degree up to
            // N + order - 1. The divisions are ordered so that they neither underflow nor overflow
            // spuriously (divide_by_powers). Node rounding adds about S / 2 * eps * |x f'| / h^N, the same
            // order as fn's rounding. Neighbouring points must differ: at h near 0.6 ulp(x), x + h and x + 2h
            // round to the same value, and the rule would return a finite but wrong value.
            for (std::size_t k = 1; k < size; ++k) {
                int const a = table.nodes[k - 1];
                int const b = table.nodes[k];
                T const x_a = a == 0 ? x : T(x + T(a) * h);
                T const x_b = b == 0 ? x : T(x + T(b) * h);
                if (!(x_a < x_b)) return std::unexpected(error::non_finite);
            }
            std::optional<T> const none;
            auto const s = detail::weighted_sum<false>(fn, table, x, h, none);
            if (!s) return std::unexpected(s.error());
            T const d = detail::divide_by_powers<N, false>(s->value, T(T(table.denominator) * h), h);
            if (!math::isfinite(d)) return std::unexpected(error::non_finite); // the quotient overflowed
            return d;
        }
    }
}
```

This is the engine for `Central<P>`, `Forward<P>` and `Backward<P>`. It applies one rule at one step.

The comment at 1148-1151 summarises why the weighted sum, divided by `denominator * h^N`, is the derivative (the
moment conditions; see the book).

The code begins:

```cpp
constexpr auto table = detail::make_table<N>(S{});            // built at compile time
if (!detail::fits(x, h, detail::reach(table))) return std::unexpected(error::non_finite);
```

The table is a `constexpr` local, so it is computed once by the compiler, and the run-time code just reads its
integers. `fits` rules out overflow of the points and, as noted, a non-finite `x`.

Then come three branches, chosen at compile time by the size of the table and the rule.

**Branch 1: two nodes (`size == 2`).** This covers f' by `Central<2>`, `Forward<1>` and `Backward<1>`. Two points
always have weights -1 and +1 over the distance between them, so the rule is just a difference, and `difference()`
does everything: the true spacing, the checks, and `non_finite` if the two points coincide. The small lambda
`point(k)` returns `x` for node 0 (so `Forward<1>` evaluates at `x` itself, not at `x + 0 * h`) and `x + k h`
otherwise.

**Branch 2: first, a check for steps below the resolution of x.**

```cpp
if (T(x + h) == x || T(x - h) == x) return std::unexpected(error::non_finite);
```

If `h` is smaller than about half the spacing of the doubles near `x`, then `x + h` rounds back to `x`, and the rule
would combine values at coinciding points. The comment explains why both sides are tested. Just below a power of two
the spacing of the doubles is different on the two sides of `x` (it halves below the power). So a step can move `x`
in one direction and not the other: at `x = -1`, a step of `0x1.8p-54` moves `x` up but not down. Testing only one
side would let a `Backward` or `Central` rule run with two points that coincide.

**Branch 2a: `Central<2>` for f''** uses `second_difference` with the real offsets, as in section 7. It evaluates
`fn(x)` itself first.

**Branch 2b: every other rule.**

1. **Neighbouring points must differ.** The loop compares each pair of consecutive points. At a step around 0.6 ulp
   of `x`, `x + h` and `x + 2h` can round to the same number. The check above passes in that case, but the rule
   would combine two identical points and return a finite, wrong value.
2. **The weighted sum:** `weighted_sum<false>`, with no rounding magnitude and no cached `fn(x)`.
3. **Divide** by `denominator * h`, then by `h` another `N - 1` times (`divide_by_powers`), and check that the result
   is finite.

**Why the nominal step `h` here, when the two-point rules use the true spacing?** The comment at 1195-1203 explains
it. With more than two points, the rounding errors of the different points don't share one distance, so dividing by
the outer-node distance doesn't cancel them; it *enlarges* them, four times for `Central<4>`. With the nominal `h`,
a power-of-two step and an `x` that is exactly representable, every point is exact, and the rule is exact for
polynomials of low enough degree. The tests rely on that: their `static_assert`s compare such results with exact
values. The rounding of the points adds about `S / 2 * eps * |x f'| / h^N`, the same order as `fn`'s own rounding.

---

## 9. Ridders' extrapolation (lines 1433-2045)

This is the most complex part of the file. A short summary of the tableau the code builds comes first, then the
pieces, then the main function from top to bottom with its state, its action and the action's helpers, then three
worked examples.

### What the code implements

The engine builds Richardson's tableau. Row `i` is a **level**: the base rule `D` at the step `h_start / 2^i`, and
the entries extrapolated from it:

```
A[0][0]
A[1][0]  A[1][1]
A[2][0]  A[2][1]  A[2][2]
A[3][0]  A[3][1]  A[3][2]  A[3][3]

A[i][0] = D(h_start / 2^i)
A[i][j] = A[i][j-1] + (A[i][j-1] - A[i-1][j-1]) / (r - 1),     r = 4^j (central) or 2^j (one-sided)
```

Each entry needs only its left neighbour, in the same row, and the entry diagonally up-left, its **diagonal parent**,
in the previous row. That is why the code keeps just two rows. The last entry of a row, `A[i][i]`, is its **diagonal
entry**, the most extrapolated one. The factor is `4^j` for the central base, whose error has even powers
of `h` only, and `2^j` for the forward base, whose error has every power.

The method estimates the error of every extrapolated entry, keeps the entry with the smallest estimate, and stops
when further levels only add rounding. Each halving of `h` multiplies the base rule's rounding by `2^N`.

### The constants (1433-1477)

**The code** (deriv.hpp, lines 1441-1446, 1457, 1467, 1477):

```cpp
template<std::size_t N, std::copy_constructible T>
constexpr std::array<T, N> filled(T const &v)
{
    return [&v]<std::size_t... I>(std::index_sequence<I...>) { return std::array<T, N>{ ((void)I, v)... }; }(
               std::make_index_sequence<N>{});
}

inline constexpr int ridders_levels = 32;

inline constexpr std::array<int, 4> ridders_divisors{ 32, 4, 4, 4 };

inline constexpr int one_sided_divisor = 32;
```

- **`filled<N>(v)` (1441-1446)** returns a `std::array<T, N>` with every element equal to `v`.

  **C++ note: why not `std::array<T, 32> a{};`?** That needs `T` to be default-constructible, which `nxx::real` does
  not require. `filled` builds the array by repeating `v` through a parameter pack: `((void)I, v)...` expands to
  `v, v, v, ...`, once per index in `std::make_index_sequence<N>`. The `(void)I,` part only uses `I` to make the
  expansion happen.

  The function needs nothing of its element type but copies of `v`, so its constraint is `std::copy_constructible`
  rather than `real`. `ridders` calls it for the two rows of its state, whose elements are `Level<T>`, a value with
  its floor, and `Level<T>` is not a real type.
- **`ridders_levels = 32` (1457)** is the total number of levels the method may compute, including restarts. It
  caps the cost, but it is only a guard: a typical f' result in double and float takes 5 to 11 levels (the
  comment). With 2 evaluations per level for central f', that caps the cost at 64. The other limits are in the
  comment.
- **`ridders_divisors`, `one_sided_divisor`** are the divisors of the default initial steps from section 5.

### `Level<T>` and `ridders_level<S, N>` (1484-1585): one entry of column 0

**The code** (deriv.hpp, lines 1484-1492, 1522-1585):

```cpp
template<real T>
struct Level
{
    T value;

    T floor;
};

template<typename S, int N, real T, typename F>
constexpr std::expected<Level<T>, error> ridders_level(F &fn, T const &x, T const &f0, T const &h)
{
    // In every branch fn is called before the chain (inside difference, second_difference or weighted_sum,
    // or directly for f_1 and f_2), so the order of its calls is that of the code; the continuations capture
    // data only, never fn. transform where the level only wraps the difference, and_then where it can still
    // fail (the last branch, whose quotient can overflow).
    if constexpr (constexpr bool central = std::same_as<S, Central<2>>; N == 1 && central) {
        return detail::difference(fn, T(x - h), T(x + h)).transform([](Difference<T> const &d) -> Level<T> {
            return Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) };
        });
    } else if constexpr (N == 1) {
        T const x_1 = T(x + h);
        T const dx = T(x_1 - x);
        T const f_1 = static_cast<T>(std::invoke(fn, x_1));
        return detail::difference_of(f0, f_1, dx).transform([](Difference<T> const &d) -> Level<T> {
            return Level<T>{ .value = d.value, .floor = detail::rounding_floor(d) };
        });
    } else if constexpr (N == 2 && central) {
        return detail::second_difference(fn, x, f0, T(x - h), T(x + h))
            .transform([&f0](SecondDifference<T> const &d) -> Level<T> {
                return Level<T>{ .value = d.value, .floor = detail::second_floor(d, f0) };
            });
    } else if constexpr (N == 2) {
        T const x_1 = T(x + h);
        T const x_2 = T(x + T(2) * h);
        T const f_1 = static_cast<T>(std::invoke(fn, x_1));
        T const f_2 = static_cast<T>(std::invoke(fn, x_2));
        return detail::second_difference_of(f0, f_1, f_2, T(x_1 - x), T(x_2 - x_1))
            .transform([&f_1](SecondDifference<T> const &d) -> Level<T> {
                return Level<T>{ .value = d.value, .floor = detail::second_floor(d, f_1) };
            });
    } else {
        constexpr auto table = detail::make_table<N>(S{});
        constexpr int k_max = detail::largest_node(table);
        // The sum of the weights' magnitudes, in units of 1 / denominator.
        constexpr int weights =
            std::ranges::fold_left(table.numerators, 0, [](int w, int c) { return w + (c < 0 ? -c : c); });
        std::optional<T> const cached = f0;
        // The continuation captures x, h and f0 by reference, and copies the constexpr integers it converts
        // to T into init-captures, as in stencil_derivative: a multiprecision T's constructor binds its
        // argument to a reference, which odr-uses a constexpr local, while for double it does not. The names
        // differ from the locals', since an init-capture of the same name shadows it (a Clang warning).
        // central is only read, which needs no capture. fn is never captured.
        return detail::weighted_sum<true>(fn, table, x, h, cached)
            .and_then([&x, &h, &f0, denominator = table.denominator, largest_k = k_max, weight_sum = weights](
                          WeightedSum<T> const &s) -> std::expected<Level<T>, error> {
                T const eps = std::numeric_limits<T>::epsilon();
                T const slope = central
                                    ? detail::saturating_quotient(detail::distance(s.f_plus, s.f_minus),
                                          T(T(2) * h))
                                    : detail::saturating_quotient(detail::distance(s.f_plus, f0), h);
                T const spread = T(T(eps / T(2)) * T(math::abs(x) + T(largest_k) * h)) * T(weight_sum);
                T const divisor = T(denominator) * h;
                T const value = detail::divide_by_powers<N, false>(s.value, divisor, h);
                T const rounding = detail::divide_by_powers<N, true>(s.magnitude, divisor, h);
                T const points =
                    detail::divide_by_powers<N, true>(detail::saturating_product(spread, slope), divisor, h);
                // A quotient that is not finite overflowed: non_finite.
                if (!math::isfinite(value)) return std::unexpected(error::non_finite);
                return Level<T>{ .value = value, .floor = detail::saturating_sum(rounding, points) };
            });
    }
}
```

A `Level` holds the base rule's estimate at one step, `value`, and its rounding floor, `floor`. `ridders_level`
computes one, and the two rows of the tableau that `ridders` keeps are arrays of `Level<T>` as well, so that every
entry of the tableau carries its floor beside its value. The base `S` is `Central<2>` or `Forward<1>`, and the
function has five branches, which `if constexpr` chooses at compile time:

| Case             | Rule                                                                                | Rounding floor               |
|------------------|-------------------------------------------------------------------------------------|------------------------------|
| N = 1, central   | `difference(fn, x - h, x + h)`                                                      | `rounding_floor`             |
| N = 1, forward   | `difference_of(f0, fn(x + h), (x + h) - x)`, reusing `fn(x)`                        | `rounding_floor`             |
| N = 2, central   | `second_difference(fn, x, f0, x - h, x + h)`                                        | `second_floor(d, f0)`        |
| N = 2, forward   | `second_difference_of(f0, fn(x + h), fn(x + 2h), ...)`: the middle point is `x + h` | `second_floor(d, fn(x + h))` |
| N = 3 or 4, both | `weighted_sum<true>` over S's table, with the nominal step                          | two parts, below             |

The first `if constexpr` declares `central` in its init-statement, and the name is visible in every branch of the
chain, the last one included. For f' and f'' the level comes from the building blocks of section 7, which divide by
the true spacing and offsets of the points as they were rounded. With the nominal step instead, the prototype's worst
case was 22 times the error estimate rather than 3.6 for central f', and 8.7 rather than 1.4 for float f'' (the
function's comment).

Each branch passes on the `std::expected` of its building block with a continuation attached, so that a failure goes
through unchanged and only a value becomes a `Level`. Where the level only wraps the difference, the continuation is
`transform` (section 2), whose function cannot fail. The last branch can still fail after the sum, because its
quotient can overflow, so its continuation is `and_then`.

**C++ note: `and_then`.** `e.and_then(f)` calls `f` with the value of `e` and returns what `f` returns, which is
itself a `std::expected`, so `f` can fail. If `e` holds an error, `f` is not called, and the error is returned.
`transform` differs only in that it wraps the result of `f` as the value.

Every branch calls `fn` before its continuation runs, inside `difference`, `second_difference` or `weighted_sum`, or
directly for `f_1` and `f_2`, and no continuation captures `fn`. So `fn` is called in the order in which the code
reads.

Each `Level` is built with designated initialisers, as in `Level<T>{ .value = d.value, .floor = ... }`.

**C++ note: designated initialisers.** C++20 lets you initialise an aggregate by the names of its members, in the
order of their declaration. A value then cannot land in the wrong member unnoticed, and a member that you leave out
takes its default member initialiser, which the state below relies on.

The floor of the last branch, for f''' and f'''', has two parts.

- `rounding` is the rounding of `fn` itself: `sum_k |w_k| value_rounding(f_k)`, the magnitude that
  `weighted_sum<true>` returns, divided by `denominator * h^N`. `value_rounding(f)` is `eps |f|` for a normal value,
  and at least the spacing of the numbers below the normal range (section 6), so the sum is `sum_k |w_k| eps |f_k|`
  wherever the values of `fn` are normal.
- `points` is the rounding of the points. These rules use the nominal step, so each point `x + k h` is off by up to
  half an ulp, about `eps/2 * (|x| + K h)` with K the largest node, and that moves the value of `fn` there by about
  this displacement times the slope `f'`. Summed with the weights, it is

  ```
  eps/2 * (|x| + K h) * |f'| * sum_k |w_k|   /  (denominator * h^N)
  ```

  The magnitude of the slope `f'` is estimated from values that the sum already has, `|f(x+h) - f(x-h)| / 2h`
  centrally and `|f(x+h) - f(x)| / h` forward, with `distance` and `saturating_quotient`, which saturate at `max`.
  That is what `f_minus` and `f_plus` in `WeightedSum` are for.

Every step saturates, and `saturating_sum` adds the two parts. The second part was measured in the prototype: its
central f''' of `exp(10x)` on [1, 3] was covered by the estimate, which means that the estimate was at least the
actual error, in 96.3% of the cases without the second part and in 99.0% with it.

In this branch `k_max` (1556) is K, the largest node, and not the `q` that the function `detail::reach()` returns.
Until 5f84e14 the local was called `reach`, which hid the name of the function. `weights` is the sum of the
magnitudes of the numerators, which `std::ranges::fold_left`, the C++23 algorithm that folds a range from the left,
computes at compile time.

The continuation of this branch captures `x`, `h` and `f0` by reference, and it copies the three integers that it
converts to `T` into init-captures of their own, `denominator`, `largest_k` and `weight_sum`. A lambda may read the
value of a `constexpr` local without capturing it, but the constructor of a multiprecision `T` binds its argument to
a reference, and a reference needs the local itself, which the lambda can reach only through a capture. For `double`
the conversion only reads the value. The init-captures have new names because an init-capture with the name of the
local would hide the local, which Clang warns about. `central` is only read, so it needs no capture.

### `propagated_floor(f_new, f_old, factor)` (1600-1607): the floor of an extrapolated entry

An entry is `A[i][j] = (r a - b) / (r - 1)`, where `a = A[i][j-1]` and `b = A[i-1][j-1]`, which is the difference form
rearranged. If `a` carries a rounding error of up to `fa` and `b` one of up to `fb`, then `A[i][j]` carries up to
`(r fa + fb) / (r - 1)`. The function computes that, with `factor` for r, and saturates each step:

```cpp
template<real T>
constexpr T propagated_floor(T const &f_new, T const &f_old, T const &factor)
{
    T largest = (std::numeric_limits<T>::max)();
    T const sum = detail::saturating_sum(detail::saturating_product(f_new, factor), f_old);
    if (sum == largest) return largest;
    return T(sum / T(factor - T(1)));
}
```

If the sum saturated to `max`, dividing it by `r - 1` would give a large but finite number that would pass for a real
floor, so the function returns `max` itself, and the floor keeps its meaning, "unknown". Unrolled, an entry is a
combination of levels whose coefficients alternate in sign, so the recursion gives exactly `sum |c_k| floor_k`, the
first-order bound on the rounding of the entry.

`extrapolate_row` (below), the one place that sets the floor of an entry, calls `propagated_floor` for the one-sided
methods only. Their columns divide by `2^j - 1`, which is small (1, 3, 7, ...), so by the time the rounding of the
newest level reaches a useful entry it has grown about 3.5 times, while the central columns divide by `4^j - 1` (3,
15, 63, ...) and let it grow only about 1.4 times. The central tableau therefore gives every entry the floor of the
newest level, and it computes no propagated floor at all.

### `ridders<S, N>(fn, x, h)` (2016-2045), from top to bottom

`ridders` runs one tableau after another, each one level after another, until a tableau ends with a result that passes
the trust test, or until the levels run out. The code is written as a state and one action. Everything that changes from
one level to the next is held in one aggregate, `RiddersState<T>`, and one function, the action `advance<S, N>`, tries
one level and updates the state, with four helpers for its steps: `extrapolate_row`, `scan_row`, `end_tableau` and
`start_tableau`. `ridders` itself only refuses an initial step that can give no tableau, evaluates fn(x) where the table
needs it, builds the state, and calls the action until the action returns a result or the budget is spent, when it
returns a failure. So one level of the method is one call of `advance`, which you can read from top to bottom, and the
members of the state are all that one level hands on to the next. The idea follows the Elm architecture as the library
Lager uses it, in which only an update applied to an action changes the model. The header implements it by hand, with no
dependency, and the action updates the state in place through a reference instead of returning a new state, so that the
two rows of 32 levels are not copied at every level. quadrature's Romberg method has the same form.

**The code** (deriv.hpp, lines 2016-2045):

```cpp
template<typename S, int N, real T, typename F>
constexpr std::expected<Estimate<T>, Failure<T>> ridders(F &fn, T const &x, T const &h)
{
    // A failure without an estimate: every way out but an untrusted result.
    auto const failure = [](error reason) {
        return std::unexpected(Failure<T>{ .reason = reason, .best = std::nullopt });
    };
    constexpr auto table = detail::make_table<N>(S{});
    constexpr bool needs_f0 = std::ranges::find(table.nodes, 0) != table.nodes.end();
    // Before fn is first called: a step that leaves no two consecutive levels cannot give a tableau, whatever
    // fn returns, so it is refused as the caller's argument.
    if (!detail::allows_two_levels<S, N>(x, h)) return failure(error::invalid_argument);
    // fn(x) is part of every level where the table has node 0 (even N centrally, always forward): evaluated
    // once, and kept across restarts. If it is not finite, no step avoids it.
    T const f0 = needs_f0 ? static_cast<T>(std::invoke(fn, x)) : T(0);
    if (!math::isfinite(f0)) return failure(error::non_finite);

    RiddersState<T> s{ .previous = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                       .row = detail::filled<ridders_levels>(Level<T>{ .value = T(0), .floor = T(0) }),
                       .h = h };
    // Each pass spends one level of the budget (ridders_levels, 32) or, at the resolution of x, sets it to 0,
    // and nothing raises it: so the loop ends after at most 32 passes.
    while (s.budget > 0)
        if (std::optional<Estimate<T>> r = detail::advance<S, N>(fn, x, f0, s)) return *std::move(r);
    // No result passed the trust test. If a tableau gave one, the caller gets it with the failure, and decides.
    if (s.untrusted) return std::unexpected(Failure<T>{ .reason = error::not_converged, .best = s.untrusted });
    // Reached only after a level went non-finite: the steps allow two consecutive levels (the walk before fn),
    // so it was a value of fn or an overflow of the computation that took them away.
    return failure(error::non_finite);
}
```

The parts of the function follow in its order: the top, the state, the loop and the action, then the check of a step
and the four helpers in the order of the method, and last the two returns after the loop.

#### The top: the refusal before fn, and fn(x) (2019-2031)

The lambda `failure` builds the `Failure<T>` for every way out that has no estimate to offer, so its `best` is empty.
Of the table of the base, `ridders` needs one fact, `needs_f0`: whether the table has the node 0, which
`std::ranges::find` decides at compile time. That is the case for even N centrally and for every N forward.

Before `fn` is called for the first time, `allows_two_levels` walks the steps that the loop would try (the check of
a step, below). A tableau needs two consecutive levels, and what `fn` returns can only take levels away. If the steps
themselves allow no two, no value of `fn` could help, so `ridders` returns `invalid_argument`, an argument for the
caller to correct, and `fn` is never called. The rule is the library's own and not part of Ridders' method
(`docs/PHASE10.1_API.md`, Behaviour B).

Where the table has the node 0, fn(x) is part of every level, and since it does not depend on the step, `ridders`
evaluates it here once, and every level and every restart reuses it. If it is not finite, no step avoids it, and the
call fails with `non_finite` at once. Where the table has no node 0, `f0` is `T(0)`, which the levels do not use.

#### `RiddersState<T>` and `Candidate<T>` (1709-1761): the state

**The code** (deriv.hpp, lines 1709-1720, 1732-1761):

```cpp
template<real T>
struct Candidate
{
    T value;

    T estimate;

    T floor;
};

template<real T>
struct RiddersState
{
    std::array<Level<T>, ridders_levels> previous;

    std::array<Level<T>, ridders_levels> row;

    T h;

    std::size_t i = 0;

    int budget = ridders_levels;

    std::optional<Candidate<T>> best{};

    T diagonal = T(0);

    int stall = 0;

    std::optional<Estimate<T>> untrusted{};
};
```

The members, and why each of them is in the state:

- `previous` and `row` are the previous row of the current tableau, `A[i-1][0..i-1]`, and its current row,
  `A[i][0..i]`. Each new entry needs only its left neighbour in the same row and its diagonal parent in the previous
  row, so two rows suffice, and the action swaps them after each level. Each entry is a `Level<T>`, its value with
  its floor, and each row has `ridders_levels` entries, as many as a tableau can have levels.
- `h` is the step of the next level. The first step of a tableau is not a member, because every step the run tries
  is half the step tried before it, whether the level continues the tableau or starts a new one, so the next step is
  all that the state needs.
- `i` is the index of the next level in the current tableau, which tells `extrapolate_row` and `scan_row` how many
  entries the new row has.
- `budget` counts the levels left to attempt, restarts included, from `ridders_levels` down.
- `best` is the best entry of the current tableau, a `Candidate<T>`. It is empty until the second level of the
  tableau, the first with an extrapolated entry. A `Candidate` holds the value of the entry, its error estimate,
  which the scan compares, and its floor, which the trust test compares.
- `diagonal` is `A[i][i]` of the last level formed, the most extrapolated entry, which the best entry must agree
  with at the end of the tableau.
- `stall` counts the levels in a row that improved no estimate.
- `untrusted` is the last result that failed the trust test. It is kept when a new tableau starts, and if no result
  passes the test, the caller receives it in the `Failure`.

`x` and fn(x) are not members: they stay the same for the whole run, so they are arguments of `advance`, as `fn` is.

`ridders` builds the state once, with a designated initialiser that names `previous`, `row` and `h`, the members
without a default member initialiser. Every other member has one, so the initialiser can leave it out. The rows start
as 32 levels of value 0 and floor 0, and no level reads an entry before a level of its own tableau has written it:
level `i` reads `previous[0..i-1]`, which level `i - 1` wrote, and writes `row[0..i]`, and a new tableau starts again
at `i = 0`. So the rows are never reset.

#### The loop, and why it ends (2036-2039)

```cpp
    // Each pass spends one level of the budget (ridders_levels, 32) or, at the resolution of x, sets it to 0,
    // and nothing raises it: so the loop ends after at most 32 passes.
    while (s.budget > 0)
        if (std::optional<Estimate<T>> r = detail::advance<S, N>(fn, x, f0, s)) return *std::move(r);
```

Each pass of the loop is one call of the action, and the loop returns the first result that the action returns. It
ends because every pass either spends one level of the budget or, at the resolution of `x`, sets the budget to 0,
and nothing raises it, so the loop runs at most 32 passes.

**C++ note: a declaration as the condition.** The `if` declares `r` and tests it by converting it to `bool`, and a
`std::optional` converts to `true` when it holds a value. `*std::move(r)` then moves the `Estimate` out of the
optional instead of copying it.

#### `advance<S, N>(fn, x, f0, s)` (1933-1962): one level

**The code** (deriv.hpp, lines 1933-1962):

```cpp
template<typename S, int N, real T, typename F>
constexpr std::optional<Estimate<T>> advance(F &fn, T const &x, T const &f0, RiddersState<T> &s)
{
    // Checked before evaluating (check_step(), which the walk before fn shares). At the resolution of x the
    // levels end, and the step uses none of the budget; a step whose points do not fit uses one level and
    // gives none.
    step_check const check = detail::check_step<S, N>(x, s.h);
    if (check == step_check::resolution) {
        s.budget = 0; // no smaller step exists, so the run ends after this tableau
        return detail::end_tableau(s);
    }
    --s.budget;
    std::expected<Level<T>, error> const level =
        check == step_check::passes ? detail::ridders_level<S, N>(fn, x, f0, s.h)
                                    : std::expected<Level<T>, error>(std::unexpect, error::non_finite);
    // fn is not finite within reach of x (or an entry, or the difference of its parents, would exceed max):
    // every earlier level's interval contained the bad point, so the whole tableau goes, and a new one starts
    // below the failing step.
    if (!level || !detail::extrapolate_row<S>(s, *level)) {
        detail::start_tableau(s);
        return std::nullopt;
    }
    bool const ends = detail::scan_row(s);
    s.diagonal = s.row[s.i].value;
    std::ranges::swap(s.previous, s.row);
    if (ends || s.budget == 0) return detail::end_tableau(s);
    s.h = T(s.h / T(2));
    ++s.i;
    return std::nullopt;
}
```

The action works in the order of the method.

1. **The check of the step.** `check_step` (below) finds whether the step `s.h` passes, overflows or lies at the
   resolution of `x`. The step is checked before anything is evaluated, and by the same function that the walk
   before `fn` calls, so that the walk and the loop cannot disagree about a step.
2. **The resolution of x.** No smaller step exists there, so the action sets `s.budget = 0`, which ends the run
   after this tableau, and it ends the tableau with `end_tableau`, whose trust test can still return a success. The
   step uses none of the budget, since the decrement comes after this test.
3. **The budget.** Every other step costs one level, a step whose points do not fit included.
4. **The level.** Where the step passes, `ridders_level` computes the level. Where it overflows, which is possible
   only for an `x` near `max` or a huge step, the action makes a `non_finite` level itself, without calling `fn`, so
   that the step is handled like any other level that is not finite.
5. **The new row.** `extrapolate_row` forms `A[i][0..i]` from the level and the previous row. `||` calls it only
   for a level that holds a value, so `*level` is safe.
6. **A level that is not finite.** For such a level, or for an entry that would exceed `max`, the action discards
   the whole tableau without a trust test, and `start_tableau` starts a new one below the failing step. Typically
   `fn` returned NaN or inf at one of the points, as when the points of `log` reach below 0. Then the levels go from
   large steps to small ones, so the interval around `x` of every earlier level contained the bad point as well:
   their values came from a function that is not smooth there, and an extrapolation built on them means nothing. A
   level whose arithmetic overflowed, with every value of `fn` finite, is discarded in the same way.
7. **The scan.** `scan_row` updates the best entry and the count of stalls, and returns whether the tableau ends.
8. **The diagonal and the swap.** The newest diagonal entry, `s.row[s.i].value`, is kept for the end of the
   tableau. `std::ranges::swap` then exchanges the two rows element by element, so that the current row becomes the
   previous one for the next level, and the old previous row becomes the space that the next level writes.
9. **The stops.** If the scan ended the tableau, or the budget is spent, `end_tableau` ends it. Otherwise the action
   halves `s.h` and moves on to the next index, and the next call tries the next level.

Because the action halves `s.h` only when the tableau continues, `s.h` still holds the last step tried when a
tableau ends, and `start_tableau` halves it for the next tableau. A level that is not finite leaves `s.h` at the
failing step in the same way. So every step the run tries is half the step before it, the walk before `fn` can
follow the same sequence, and a restart goes straight below the smallest step that the old tableau tried.

**C++ note: `std::unexpect`.** `std::expected<Level<T>, error>(std::unexpect, error::non_finite)` constructs the
error state in place, and the tag `std::unexpect` selects that constructor. Both arms of the conditional operator
then have the same type.

#### `check_step<S, N>(x, h)` and `allows_two_levels<S, N>(x, h)` (1612-1702): which steps can be used

**The code** (deriv.hpp, lines 1612-1619, 1640-1664, 1689-1702):

```cpp
enum class step_check {
    passes,
    overflows,
    resolution
};

template<typename S, int N, real T>
constexpr step_check check_step(T const &x, T const &h)
{
    // static: MSVC cl evaluates a function's constexpr locals again on each call in constant evaluation, so
    // the walk's up to 32 calls rebuilt the table and exceeded /constexpr:steps; static evaluates them once.
    static constexpr auto table = detail::make_table<N>(S{});
    static constexpr std::size_t size = table.nodes.size();
    // The points of a level reach x +- K h (K = 1 or 2 centrally, N forward).
    static constexpr int q = detail::reach(table);
    // The nodes and 0 are the consecutive integers lo ... hi for both bases: these points must differ.
    static constexpr int lo = table.nodes[0] < 0 ? table.nodes[0] : 0;
    static constexpr int hi = table.nodes[size - 1] > 0 ? table.nodes[size - 1] : 0;
    if (!(h > T(0))) return step_check::resolution;
    if (!detail::fits(x, h, q)) return step_check::overflows;
    auto const point = [&x, &h](int k) -> T {
        if (k == 0) return x;
        return T(x + T(k) * h);
    };
    // Every pair of neighbouring points before k differs. k runs once over the rule's nodes from lo to hi - 1,
    // a fixed range of at most a few integers, so the loop ends. It stays a loop by the user's answer to Q5;
    // adjacent_find over std::views::iota is deferred (docs/deriv/PHASE10.2_API.md, finding 9e).
    for (int k = lo; k < hi; ++k)
        if (point(k) == point(k + 1)) return step_check::resolution;
    return step_check::passes;
}

template<typename S, int N, real T>
constexpr bool allows_two_levels(T const &x, T const &h)
{
    bool previous = false; // whether the step before this one passed
    T h_i = h;
    for (int budget = ridders_levels; budget > 0; --budget, h_i = T(h_i / T(2))) {
        step_check const check = detail::check_step<S, N>(x, h_i);
        if (check == step_check::resolution) return false;
        bool const passes = check == step_check::passes;
        if (passes && previous) return true;
        previous = passes;
    }
    return false;
}
```

`step_check` names the three answers. `passes` means that a level can be formed: the step is positive, and its
points fit and differ. `overflows` means that the step is too large for `x`, so that `fits` fails: the step gives no
level, but a smaller step may. `resolution` means that the step is not positive or that neighbouring points
coincide, which is the resolution of `x`, where the levels end.

`check_step` tests in an order that forms the points only where they are finite. It first tests `!(h > T(0))`, which a
NaN fails as well, because after many halvings a tiny step can have underflowed to 0. Then `fits` tests, with a margin
(section 6), that every point and the divisor are finite. Only then does the function form the points and compare each
with its neighbour, from `x + lo h` to `x + hi h`, because below the resolution of `x` the points coincide, and at a
step near 0.6 ulp, `x + h` and `x + 2h` round to the same value. The lambda `point` returns `x` itself for the node 0,
so that the point at 0 is exactly `x`. The loop over `k` runs over a few integers, and it stays a loop by the answer to
Q5 in `docs/deriv/PHASE10.2_API.md`, which deferred `adjacent_find` over `std::views::iota`.

The constants of the rule come from S and N in this one place: `q = reach(table)` for `fits`, and `lo` and `hi`, the
lowest and the highest node with 0 included, so that `lo` to `hi` are consecutive integers for both bases. Since the
walk before `fn` and the level loop both call `check_step`, they cannot use different constants. The five constants
are `static constexpr`, which a `constexpr` function may declare since C++23, and the `static` is there for one
compiler. MSVC cl evaluates the `constexpr` locals of a function again on each call in a constant evaluation, so the
up to 32 calls of the walk rebuilt the table each time and exceeded the limit of cl on the steps of a constant
evaluation (`/constexpr:steps`). A `static constexpr` local is evaluated once.

`allows_two_levels` is the walk before `fn`. It tries the steps `h`, `h/2`, `h/4` and so on, as the loop would, each
formed from the one before by halving in `T` and not as `h / 2^k`, because halving can round in a decimal `T`. Each
step uses one of the `ridders_levels` that the loop may spend, whatever `fn` would return there, and a step that
fails `fits` uses one and gives no level. Since `fits` only gets easier as `h` shrinks, such steps come first. The
walk returns `true` at the first two consecutive steps that pass, and `false` at the first step at the resolution of
`x`, which ends the loop as well, or when the budget is spent. So it refuses exactly the initial steps for which the
loop could never form a tableau. Usually the first two steps pass, and the walk costs two checks.

#### `extrapolate_row<S>(s, level)` (1777-1799): the new row

**The code** (deriv.hpp, lines 1777-1799):

```cpp
template<typename S, real T>
constexpr bool extrapolate_row(RiddersState<T> &s, Level<T> const &level)
{
    // Column j removes the h^(2j) term centrally (r = 4^j) and the h^j term one-sided (r = 2^j); see ridders().
    constexpr bool central = std::same_as<S, Central<2>>;
    constexpr int ratio = central ? 4 : 2;
    s.row[0] = level;
    T factor = T(1);
    // Both the difference and the sum are checked before they are formed: finite entries of opposite sign can
    // differ by more than max. j runs once from 1 to i, so the loop ends.
    for (std::size_t j = 1; j <= s.i; ++j) {
        factor = T(factor * T(ratio));
        if (!detail::sum_fits(s.row[j - 1].value, T(T(0) - s.previous[j - 1].value))) return false;
        T const correction = T((s.row[j - 1].value - s.previous[j - 1].value) / (factor - T(1)));
        if (!detail::sum_fits(s.row[j - 1].value, correction)) return false;
        s.row[j].value = T(s.row[j - 1].value + correction);
        if constexpr (central)
            s.row[j].floor = level.floor;
        else
            s.row[j].floor = detail::propagated_floor(s.row[j - 1].floor, s.previous[j - 1].floor, factor);
    }
    return true;
}
```

The function writes the new row `A[i][0..i]` of the state. `row[0]` is the level itself, value and floor. Each
further entry is the tableau formula of "What the code implements", in Burden's difference form, with the factor
`r = ratio^j`, which is `4^j` centrally and `2^j` for the forward base. Both the difference and the sum are checked
with `sum_fits` before they are formed, because finite entries of opposite sign can differ by more than `max`, and
the function returns `false` where the difference or the entry would exceed `max`, so that the action discards the
tableau.

This is the one place that sets the floor of an entry, and `if constexpr` chooses how. Centrally every entry takes
the floor of the newest level, as chosen with the prototype in Phase 3. For the forward base the floor of each entry
is `propagated_floor` of the floors of its left neighbour and its diagonal parent, with the same factor. So central
Ridders computes no propagated floor, which it would never read, and the scan reads `entry.floor` for both bases.

The base is told apart as in `ridders_level`, by `std::same_as<S, Central<2>>`. `ridders` serves the two bases
`Central<2>` and `Forward<1>`, so every base that is not central is the forward one.

#### `scan_row(s)` (1820-1843): the best entry, and the stalls

**The code** (deriv.hpp, lines 1820-1843):

```cpp
template<real T>
constexpr bool scan_row(RiddersState<T> &s)
{
    bool improved = false;
    // j runs once from 1 to i, so the loop ends.
    for (std::size_t j = 1; j <= s.i; ++j) {
        Level<T> const &entry = s.row[j];
        T const change = detail::distance(entry.value, s.previous[j - 1].value);
        if (change == T(0)) {
            s.best = Candidate<T>{ .value = entry.value, .estimate = entry.floor, .floor = entry.floor };
            return true;
        }
        T const estimate = change < entry.floor ? entry.floor : change;
        if (!s.best || estimate < s.best->estimate) {
            s.best = Candidate<T>{ .value = entry.value, .estimate = estimate, .floor = entry.floor };
            improved = true;
        }
    }
    if (s.i > 0) {
        s.stall = improved ? 0 : s.stall + 1;
        if (s.stall == 2) return true;
    }
    return false;
}
```

For each new extrapolated entry, with `j` from 1 to `i`, the scan estimates the error of the entry and keeps the
entry with the smallest estimate seen in this tableau, unless an entry equals its parent: the scan then stores that
entry, whatever the best entry before it was (the last item below).

- The estimate is the change from the diagonal parent, `|A[i][j] - A[i-1][j-1]|`. It is the textbook
  successive-approximation estimate, an estimate of the error and not a bound on it.
- The estimate is never below the floor of the entry. The rounding noise in an entry is about its floor, so a
  smaller estimate cannot be trusted, and since the scan picks the smallest of many noisy estimates, its choice leans
  towards estimates that are too low by chance. Without the floor, the estimate was below the actual error in 58% of
  the prototype's random cases.
- `!s.best ||` stores the first entry that the scan of a tableau reads, so a tableau has a best entry from its second
  level on. `||` evaluates its right side only where a best entry exists, so `s.best->estimate` is safe. The strict
  `<` keeps the first of two equal estimates.
- An entry equal to its parent, `change == T(0)`, ends the tableau, because nothing is left to learn. It is stored
  with its floor as both its estimate and its floor. This happens for polynomials and for a derivative that is
  exactly 0, which by the function's comment then costs 4 to 6 evaluations instead of 64. A case that agrees exactly
  only in a later column costs more. The function returns before it counts a stall.

Each halving of the step multiplies the rounding of the base rule by `2^N`, so once two levels in a row improve no
estimate, more levels only add rounding, and the scan returns `true` to end the tableau. One level is not enough: in
the prototype, a Runge-function case then stopped early, with an error of 3.7e-5. The first level of a tableau has no
extrapolated entry, so it can improve nothing, and the scan does not count it (`s.i > 0`).

#### `end_tableau(s)` (1888-1912): the diagonal check and the trust test

**The code** (deriv.hpp, lines 1888-1912):

```cpp
template<real T>
constexpr std::optional<Estimate<T>> end_tableau(RiddersState<T> &s)
{
    if (!s.best) {
        // A tableau has a best entry from its second level on, and advance() ends one after its first level
        // only at the resolution of x or with the budget spent, both with the budget at 0.
        assert(s.budget == 0);
        return std::nullopt;
    }
    // The reference into s.best lives in this block only: start_tableau(), below, resets s.best, and a use of
    // the reference after that would be undefined behaviour.
    {
        Candidate<T> const &best = *s.best;
        T const disagreement = detail::distance(best.value, s.diagonal);
        T const abs_error = best.estimate < disagreement ? disagreement : best.estimate;
        Estimate<T> result{ .value = best.value, .abs_error = abs_error };
        if (bool const untrusted =
                abs_error >= T(math::abs(best.value) / T(4)) && T(abs_error / T(64)) > best.floor;
            !untrusted)
            return result;
        s.untrusted = result;
    }
    detail::start_tableau(s);
    return std::nullopt;
}
```

The statements that read `best` stand in a block of their own because `best` is a reference into `s.best`, which
`start_tableau` resets, so the block closes the reference's scope before that call, and no later line can read
through a reference to an object that is gone.

A tableau without a best entry gives nothing. That happens only with the budget at 0, because a tableau has a best
entry from its second level on, and the action ends a tableau after its first level only at the resolution of `x` or
with the budget spent, both of which leave the budget at 0. The run then ends. The `assert` states that fact, which
only a mistake in this file could break.

The best entry must also agree with the most recent diagonal entry, and the larger of its estimate and its distance to
that entry, which `distance` saturates at `max`, is the `abs_error` of the result. An entry can look good by accident,
when two neighbouring entries agree while both are wrong. This is aliasing, which is typical for oscillating functions,
and the agreement with the latest, most extrapolated entry catches most of it: it cut the share of the prototype's cases
whose estimate fell below the actual error from 3.9% to under 1%.

A result is untrusted when both conditions of the test hold:

1. `abs_error >= |best| / 4`: the estimated error is at least a quarter of the value's magnitude, as computed in `T`,
   so the result has at most two correct bits by its own estimate.
2. `abs_error / 64 > best.floor`: the estimated error is more than 64 times what rounding explains. So it is not
   rounding that went wrong, and `fn` misbehaves within the first step of the tableau without producing a value that
   is not finite: a pole near `x`, aliasing, or, for a one-sided method, `fn` varying on a scale far below that step.

The second condition protects a derivative that is 0 or tiny. Where its estimate is about its floor, the condition fails
and the result is accepted, although the first condition holds. The test divides rather than multiplies, because the
floor may be `max`, and `64 * best.floor` could overflow, while a division cannot. In the prototype, the factor 1
instead of 4 left the estimate below the actual error for 11 of 400 poles `1/(x - a)` with f', and for 32 with f'',
where the factors 4 and 16 left none. For the floor, the factors 16 to 256 gave identical results.

A trusted result is returned, and `advance` and `ridders` return it in turn. An untrusted one is kept in
`s.untrusted`, and `start_tableau` starts a new tableau below the last step tried. If levels remain, the run goes
on. If the budget is spent, or the tableau ended at the resolution of `x`, the loop ends, and the caller receives the
untrusted result as the `best` of a `not_converged` failure. Where the levels end makes no difference to that, since
otherwise the same function would alternate between a result and a failure as the initial step halves.

**C++ note: `if` with an initialiser.** `if (bool const untrusted = ...; !untrusted)` declares `untrusted` for the
`if` statement alone and then tests the condition after the semicolon, so the name does not reach the rest of the
function.

#### `start_tableau(s)` (1859-1866): where a new tableau starts

**The code** (deriv.hpp, lines 1859-1866):

```cpp
template<real T>
constexpr void start_tableau(RiddersState<T> &s)
{
    s.h = T(s.h / T(2));
    s.i = 0;
    s.best.reset();
    s.stall = 0;
}
```

A new tableau starts with the next step below the last one tried, at index 0, with no best entry and no stalls. The
function is the one place that says so, for both ways to a new tableau, a level that is not finite (in `advance`) and
a result that fails the trust test (in `end_tableau`), and in both `s.h` is the last step tried.

This "fast descent" came in Phase 5, for all three Ridders methods. Restarting at half the first step of the previous
tableau evaluated the same large steps again, and the levels ran out before the step reached the scale of `fn`.
Measured in the prototype, that slower descent missed poles 1e-3 and 1e-4 from `x` with central Ridders, where the
results of f'' to f'''' were off by 1 to 11 and their estimates did not cover the error, and the one-sided methods
failed at `sqrt` and `log` at 1e-6 and 1e-8. A case that the slower descent handled can lose up to 8 times in
accuracy, and restarts that overlap one or two levels did worse on every measure.

The rows are not reset, since a level reads only entries that its own tableau has written (the state, above).
`diagonal` is written by the levels of the new tableau before its end reads it, and `untrusted` is kept.

#### The two last returns (2040-2044)

```cpp
    // No result passed the trust test. If a tableau gave one, the caller gets it with the failure, and decides.
    if (s.untrusted) return std::unexpected(Failure<T>{ .reason = error::not_converged, .best = s.untrusted });
    // Reached only after a level went non-finite: the steps allow two consecutive levels (the walk before fn),
    // so it was a value of fn or an overflow of the computation that took them away.
    return failure(error::non_finite);
```

When the loop ends without a result, no result of a tableau passed the trust test. If a tableau gave one, the last
of them, from the smallest steps, goes to the caller in a `Failure` with the reason `not_converged`, and its
`abs_error` is at least a quarter of its value as computed in `T`, so the caller decides whether it is accurate
enough. Otherwise the call fails with `non_finite` and an empty `best`. The walk before `fn` made sure that the steps
allow two consecutive levels, so a value of `fn`, or an overflow of the computation, must have taken them away.

### Worked example 1: a smooth function, f' of exp at x = 1 from h = 1/32

The table shows the error `A[i][j] - e` of each entry, from the prototype trace; the library's result is identical.

**`Ridders` (central, r = 4^j):**

```
i  h      floor    A[i][0]   A[i][1]   A[i][2]   A[i][3]   A[i][4]   A[i][5]   best so far
0  2^-5   1.9e-14  +4.4e-4                                                   -
1  2^-6   3.9e-14  +1.1e-4   -5.4e-9                                         A[1][1], est 4.4e-4
2  2^-7   7.7e-14  +2.8e-5   -3.4e-10  +2.8e-14                              A[2][2], est 5.4e-9
3  2^-8   1.5e-13  +6.9e-6   -2.1e-11  -2.2e-15  -2.7e-15                    A[3][3], est 1.5e-13 (the floor)
4  2^-9   3.1e-13  +1.7e-6   -1.3e-12  -1.7e-14  -1.8e-14  -1.8e-14          no improvement (stall 1)
5  2^-10  6.2e-13  +4.3e-7   -2.4e-13  -1.6e-13  -1.7e-13  -1.7e-13  -1.7e-13 no improvement (stall 2): stop
```

Read it like this.

- **Column 0 is the plain central difference.** Its error falls by 4 with each halving of `h`, as `h^2` predicts.
  Even at the smallest step it is only 4e-7.
- **Each column to the right removes one more error term.** At level 1, combining two errors of 4.4e-4 and 1.1e-4 (4
  times smaller) cancels almost all of it: 5.4e-9. By `A[3][3]` the error is 2.7e-15, about the accuracy of the
  value of `e` itself.
- **The estimates are pessimistic early on.** At level 1 the estimate is 4.4e-4: the change from `A[0][0]`, whose
  error it really measures. The actual error of `A[1][1]` is 5.4e-9. Each new level's estimate is roughly the
  previous best entry's actual error.
- **The floor doubles at each level**, because for f' rounding grows like `1/h`. At level 3 the change,
  `|A[3][3] - A[2][2]| = 3e-14`, is below the floor of 1.5e-13, so the estimate becomes the floor. The method
  refuses to claim more accuracy than rounding allows.
- **Then rounding wins.** At levels 4 and 5 the entries get worse (1.8e-14, then 1.7e-13), and no estimate improves.
  After two such levels the tableau stops.
- **The diagonal check:** `|A[3][3] - A[5][5]|` is about 1.6e-13, slightly above the best estimate, so
  `abs_error = 1.6e-13`.
- **The untrusted test:** 1.6e-13 is far below `|best| / 4`, so the result is trusted.

The result is 2.7182818284590424 (actual error 3e-15) with `abs_error` 1.6e-13. It cost 12 evaluations: 6 levels
of 2.

**`ForwardRidders`, same function and step (r = 2^j):**

```
i  h      A[i][0]   ...   best entry's error   estimate
0  2^-5   +4.3e-2
...
5  2^-10  +1.3e-3   ...   A[5][5]: +1.9e-13     6.5e-12 (the propagated floor)
6, 7      no improvement: stop
```

The first column is much worse: first order, 4.3e-2 at the first step, against 4.4e-4 centrally. Each column
removes only one power of `h`, so the best entry, `A[5][5]` with an error of 1.9e-13, is reached after 6 levels
instead of 4.

- **The estimate is the propagated floor.** At that entry it is 6.5e-12, five times the level's own floor of 1.2e-12,
  because columns divided by `2^j - 1` amplify rounding, as described under `propagated_floor`.
- **The result** is 2.7182818284592369, with `abs_error` 6.5e-12. It costs 9 evaluations: `fn(1)` once, then 8
  levels of 1.

### Worked example 2: a non-finite value, f' of log at x = 0.01 (the default step)

This is the example in the doc comment of `Ridders`. The default initial step is `max(0.01, 1) / 32 = 0.03125`, so
the first level evaluates `log` at `0.01 - 0.03125 = -0.02125`, where it is NaN. What happens, level by level:

```
tableau 1:  h = 1/32    x - h = -0.02125   log is NaN  -> non-finite level: restart at h/2
tableau 2:  h = 1/64    x - h = -0.005625  log is NaN  -> non-finite level: restart at h/2
tableau 3:  h = 1/128   x - h = 0.0021875  fine; D = 134.2
            h = 1/256                            D = 105.6
            ...                                  (the column-0 errors fall by 4 per level)
            h = 2^-16 (1.5e-5)                   D = 100.00008
            two levels without improvement: stop
```

Each failed level still cost two evaluations: `difference()` evaluates both points before it checks them. The
result is 100.00000000000504 (exact 100, relative error 5e-14), with `abs_error` 1.8e-11, for 24 evaluations: 2
failed levels and 10 good ones, 2 evaluations each.

Note that the first column is far from 100 at first (134 at h = 1/128, where the step is almost as large as `x`), yet
the extrapolated entries converge.

### Worked example 3: an untrusted result, a pole close to x

`fn(t) = 1 / (t - 1.001)` at `x = 1`. The pole is at a distance of 0.001, far less than the default step of 1/32.
The exact derivative is `-1 / (1 - 1.001)^2`, about -1,000,000.

```
tableau 1:  h = 1/32     D = +1,025       (the points straddle the pole: x + h = 1.031 > 1.001)
            h = 1/64     D = +4,113
            h = 1/128    D = +16,657
            h = 1/256    D = +70,132      two levels without improvement: stop
            best = +5,142, abs_error = 88,400
            untrusted: 88,400 >= |5,142| / 4 = 1,286, and 88,400 / 64 = 1,381 > floor (9e-13)
            -> kept in s.untrusted; restart at s.h / 2 = 1/512
tableau 2:  h = 1/512    D = +355,278     (x + h = 1.00195, still beyond the pole)
            h = 1/1024   D = -21,586,298  (now below the pole, but very close to it)
            h = 1/2048   D = -1,313,057
            ...
            h = 2^-20    D = -1,000,000.9
            stop; best = -1,000,000.0000002214, abs_error = 5.8e-8: trusted
```

Every value of `fn` was finite: the points never hit the pole exactly. So no non-finite level occurred, and without
the untrusted test the method would have returned `+5,142`, wrong in sign and size, from the first tableau. The
untrusted test spotted it: an error estimate larger than the value, and nothing to do with rounding. The restart
went straight to the next smaller step, 1/512, rather than back to 1/64.

The final result has a relative error of 1.2e-15 and cost 32 evaluations: 4 levels in the first tableau and 12 in
the second, 2 evaluations each. Because the restart continues the halving where the first tableau stopped, the
steps form one unbroken sequence from 1/32 down to 2^-20. Only the tableau around them was rebuilt.

---

## 10. `BackwardRidders` and `Mirrored` (lines 1580-1606, 1628-1636)

`BackwardRidders` must evaluate `fn` only at `x` and below. The trick: reflect the function. Let `g(t) = fn(-t)`.
Then the points above `-x` for `g` are the points below `x` for `fn`, and by the chain rule

```
g^(N)(-x) = (-1)^N * fn^(N)(x)
```

So the code runs the forward engine on `g` at `-x`, and flips the sign for odd N (shortened from the first branch of
`derivative_with_step`, shown in full in section 2):

```cpp
Mirrored<F, T> mirrored{ std::addressof(fn) };              // g(t) = fn(-t)
return detail::ridders<Forward<1>, N>(mirrored, T(-x), h)
       .transform([](Estimate<T> e) { if constexpr (N % 2 == 1) e.value = T(-e.value); return e; });
```

`abs_error` is a magnitude and stays as it is.

**Why mirror instead of writing a backward engine?** The comment at 1625-1627 gives the reasons.

- **The points are exactly right.** The forward engine evaluates `g` at `fl(-x + k h)`, so `fn` receives
  `-fl(-x + k h)`. Negation is exact, and IEEE rounding is symmetric (`fl(-a) = -fl(a)`), so that equals
  `fl(x - k h)`: precisely the point a backward rule would use.
- **All the code and tuning are shared.** The forward engine, its floors and its stopping rules are reused as they
  are, so the two methods have the same accuracy, cost and limits by construction.
- **A `Backward<1>` table would differ.** Its nodes would be -N to 0, so it would sum its terms starting from
  `x - N h`, which rounds differently. And the engine's one-sided logic tests "the first node is 0".

**`Mirrored<F, T>` (1590-1606)** is the function `g`:

```cpp
template<typename F, real T>
struct Mirrored
{
    F *fn;

    constexpr T operator()(T const &t) const
    {
        T const point = -t;
        return static_cast<T>(std::invoke(*fn, point));
    }
};
```

It holds a pointer to the user's `fn` and, when called with `t`, calls `fn(-t)`, with `-t` stored as a named
`T const` lvalue as everywhere else.

**Why a struct with a pointer, and not the obvious lambda `[&fn](T const &t) { return fn(-t); }`?** When the user
passes a free function, `F` is a *function type*, and the lambda captures a reference to a function. MSVC 19.51
rejects that in constant evaluation with "a read of an uninitialized symbol", while GCC and Clang accept it. It was
reproduced in isolation in Phase 5. With a pointer, `F *` is a function pointer for a function and an object pointer
for a lambda, and it works on all compilers. `std::addressof(fn)` is used instead of `&fn` in case a user's callable
type overloads `operator&`.

---

## 11. `derivative_of`: a derivative as a callable (lines 1831-1917)

**The code** (deriv.hpp, lines 1845-1875, 1914-1917):

```cpp
template<typename M, int N, typename G>
struct DerivativeOf
{
    G fn;

    template<typename H>
    constexpr DerivativeOf(std::in_place_t, H &&f) : fn(std::forward<H>(f))
    {}

    template<typename Self, real T>
    requires nxx::detail::callable<decltype((std::declval<std::remove_reference_t<Self> &>().fn)), T>
             && detail::exact_weights<M, N, T>
    constexpr std::expected<Estimate<T>, error> operator()(this Self &&self, T const &x)
    { return detail::derivative_default<M, N>(self.fn, x); }
};

template<typename M = Central<2>, auto N = 1, typename F>
requires detail::method<M> && detail::valid_order<N> && std::constructible_from<std::decay_t<F>, F>
[[nodiscard]] constexpr auto derivative_of(F &&fn)
{ return detail::DerivativeOf<M, static_cast<int>(N), std::decay_t<F>>{ std::in_place, std::forward<F>(fn) }; }
```

Some algorithms take a function as an argument. Newton's method for roots needs `f'`, for instance. `derivative_of`
packages "the derivative of `fn`" as such a function:

```cpp
auto d = derivative_of<Ridders, 2>(fn);   // d(x) gives the same result as derivative<Ridders, 2>(fn, x)
auto r = d(1.0);                          // a std::expected<Estimate<double>, error>
```

**`derivative_of(F &&fn)` (1914-1917)** returns a `DerivativeOf<M, N, std::decay_t<F>>` holding a *copy* of `fn`.

- **`std::decay_t<F>`** is "the type you'd get by passing `fn` by value": a reference is removed, and a function type
  becomes a function pointer. So a lambda is copied (or moved, if passed as a temporary), and a free function is
  stored as a pointer.
- **Why a copy.** It means `d` stays valid when the original `fn` goes out of scope. The doc comment explains how to
  share instead of copying: pass `std::ref(fn)`, and keep `fn` alive.
- **The constraint.** It is only `std::constructible_from<std::decay_t<F>, F>`. At this point the real type `T` isn't
  known (it is decided at each call `d(x)`), so the callable and exactness checks can't be made yet.

**`DerivativeOf<M, N, G>` (1845-1875)** has one member, `G fn`, and two functions.

**The constructor:**

```cpp
template<typename H>
constexpr DerivativeOf(std::in_place_t, H &&f) : fn(std::forward<H>(f)) {}
```

- **Why a constructor at all.** Without one, `DerivativeOf` would be an aggregate and `fn` would be *copy-initialised*,
  which refuses a type whose copy or move constructor is `explicit`. The constraint on
  `derivative_of` promises that any `G` constructible from `F` works, so the member must be *direct-initialised*,
  `fn(std::forward<H>(f))`. The Codex review of Phase 3 found this gap.
- **The `std::in_place` tag.** A constructor template taking just `H &&` would also match when someone copies a
  non-const `DerivativeOf`, and it would win over the copy constructor. Requiring the tag as the first argument rules
  that out.

**The call operator:**

```cpp
template<typename Self, real T>
requires nxx::detail::callable<decltype((std::declval<std::remove_reference_t<Self> &>().fn)), T>
         && detail::exact_weights<M, N, T>
constexpr std::expected<Estimate<T>, error> operator()(this Self &&self, T const &x)
{ return detail::derivative_default<M, N>(self.fn, x); }
```

**C++ note: the explicit object parameter ("deducing this", C++23).** `this Self &&self` makes the object the call
was made on into an ordinary, deduced parameter. If `d` is a non-const object, `Self` is `DerivativeOf &` and
`self.fn` is non-const; if `d` is const, `self.fn` is const. One function covers both, and `fn` is called with the
same constness as `d`. That matters for a `mutable` lambda, which can only be called when non-const: it works
through a non-const `d` and is rejected through a const one, the same rule as `std::bind_front`.

**The constraint.** It spells out `derivative`'s conditions directly: `fn` callable with `T`, and exact weights. It
doesn't just ask "would `derivative<M, N>(self.fn, x)` compile?". Asking that would run overload resolution on
`derivative`, which for float f'' would select the deprecated twin and warn.

**The body.** It calls `detail::derivative_default` directly, which is why **calls through `derivative_of` never
warn**. The doc comment explains why that is intended: the call `d(x)` usually happens inside some algorithm in a
header, where the user couldn't put a pragma, so a warning there could not be silenced.

---

## 12. `std::formatter<nxx::deriv::error>` (lines 1921-1957)

**The code** (deriv.hpp, lines 1922-1957):

```cpp
namespace std {

    template<>
    struct formatter<nxx::deriv::error> : formatter<string_view>
    {
        template<typename FormatContext>
        auto format(nxx::deriv::error e, FormatContext &ctx) const
        {
            // No default: a new enumerator makes the compilers warn here (-Wswitch) until its name is added.
            string_view name = "unknown";
            switch (e) {
            case nxx::deriv::error::non_finite:
                name = "non_finite";
                break;
            }
            return formatter<string_view>::format(name, ctx);
        }
    };

} // namespace std
```

This lets you print an error: `std::println("no estimate: {}", r.error())` prints `no estimate: non_finite`.

- **It inherits from `std::formatter<std::string_view>`**, so it gets the string's parsing of format options for
  free: `{:>12}` right-aligns the name in 12 characters.
- **Its `format` maps the enumerator to its name** with a `switch` and hands the name to the string formatter.
- **The `switch` has no `default:` case, on purpose.** If someone adds an enumerator to `error` and forgets this
  function, compilers warn (`-Wswitch`) that the new value isn't handled, and with warnings as errors the build
  stops. A `default:` would silence that. The initial `"unknown"` only covers a value outside the enumeration,
  produced by a cast.

---

## 13. Habits you will see everywhere, and why

| Habit                                                | Why                                                                                                                                       |
|------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------|
| `T(1)`, `T(2)`, never `1.0`                          | a `double` literal would silently reduce a 50-digit `T` to 53 bits (section B)                                                            |
| `T const v = T(a + b)`, never `auto`                 | Boost.Multiprecision returns an expression template from `a + b`; `auto` would store an unevaluated object holding references (section B) |
| `static_cast<T>(std::invoke(fn, p))`                 | `std::invoke` handles member pointers like `&Real::square`; the cast evaluates an expression-template result at once                      |
| points stored as named `T const` before calling `fn` | `fn` always receives a `T const` lvalue, the exact form `callable` checks, so a callable that rejects temporaries works                   |
| `(std::numeric_limits<T>::max)()`                    | the parentheses stop a `max` macro (from `<windows.h>`) from expanding                                                                    |
| `detail::...`, `math::...` written out               | ADL can't pick a same-named function from the namespace of a user's `T` or `F` (section B)                                                |
| check, *then* compute                                | in constant evaluation an overflow or NaN is a compile error, not a value (section A)                                                     |
| `!(h > T(0))` instead of `h <= T(0)`                 | every comparison with NaN is false, so this form rejects a NaN as well                                                                    |
| `if constexpr` dispatch, no virtual functions        | each method and order is a separate function, with no run-time choice                                                                     |
| `constexpr auto table = make_table<N>(S{})`          | each table is built by the compiler; the run-time code only reads integers                                                                |
| saturate floors, never values                        | a floor of `max` reads as "unknown"; a value that would overflow is `non_finite`                                                          |

---

## 14. Check yourself

Each answer is hidden under its question; CLion's Markdown preview shows them as expandable sections.

<details><summary>1. Why does <code>derivative&lt;Central&lt;2&gt;, 2&gt;(fn, 1.0f)</code> warn, but <code>derivative_of&lt;Central&lt;2&gt;, 2&gt;(fn)(1.0f)</code> doesn't?</summary>

The first call matches both the plain overload and its deprecated twin. The twin's constraint adds `noisy<2, float>`
to the plain one, so it subsumes it and wins, and calling a `[[deprecated]]` function warns at the call.
`DerivativeOf::operator()` calls `detail::derivative_default` directly, so it never goes through overload resolution
of `derivative`.
</details>

<details><summary>2. How many points does <code>Central&lt;4&gt;</code> use for f''? For f'''?</summary>

P + N - 1. That is 5 for f'' (nodes -2 ... 2, with 0) and 6 for f''' (-3 ... 3, without 0).
</details>

<details><summary>3. Why does the two-point rule divide by <code>x_hi - x_lo</code>, while <code>Central&lt;4&gt;</code> divides by <code>12 h</code>?</summary>

For two points, dividing by their real distance makes the rule the exact slope through the points actually
evaluated, so the rounding of the points cancels. With more points, the points' rounding errors don't share a single
distance, and dividing by the outer distance would amplify them (4 times for `Central<4>`). With the nominal step
and a power-of-two `h`, the rule stays exact for polynomials.
</details>

<details><summary>4. In <code>ridders</code>, a level is non-finite. Why throw away the whole tableau and not just that level?</summary>

Where a value of `fn` was not finite, the bad point is within this level's interval around `x`, and every earlier level
used a larger step, so its interval contained the bad point too. Their values came from a function that is not smooth
there, and the extrapolation built on them is meaningless. The next tableau starts at half the failing step
(`start_tableau`).
</details>

<details><summary>5. Why does the one-sided engine carry floors through the tableau (<code>propagated_floor</code>), while the central one uses the newest level's floor?</summary>

One-sided columns divide by 2^j - 1 (1, 3, 7, ...), which amplifies the newest level's rounding about 3.5 times. The
central ones divide by 4^j - 1 (3, 15, 63, ...), about 1.4 times. With the level's own floor, forward f' was covered
in 97.5% of the prototype's cases (worst 8.9 times the estimate); with the propagated floor, in 99.4% (worst 2.6).
Central was tuned with the level floor in Phase 3 and keeps it.
</details>

<details><summary>6. Where is fn(x) evaluated for <code>Ridders</code> f'? For <code>Ridders</code> f''?</summary>

For f', nowhere: `Central<2>`'s f' table has no node 0, so `needs_f0` is false. For f'', once, at the top of
`ridders`, and it is reused by every level and every restart.
</details>

<details><summary>7. Why is <code>BackwardRidders</code> not simply <code>ridders&lt;Backward&lt;1&gt;, N&gt;</code>?</summary>

The engine tells its two bases apart by `std::same_as<S, Central<2>>` (in `ridders_level` and `extrapolate_row`), so
every other base takes the forward branches: the levels of f' and f'' form the points `x + h` and `x + 2h` themselves,
and the floor of f''' and f'''' estimates the slope forward from `f(x)` and `f(x + h)`. A backward table has no node
above 0, so it has none of the points `x + h` and `x + 2h`. The mirror reuses the forward engine unchanged and still
passes `fn` exactly the points `x - k h`. A `Backward<1>` table would also sum its terms in a different order and round
differently.
</details>

<details><summary>8. A half-precision type has 11 significant bits. What stops <code>derivative&lt;Central&lt;10&gt;, 4&gt;</code> from compiling for it, and why isn't it a hard error?</summary>

`exact_weights<Central<10>, 4, half>`: `largest_weight_integer` is 6,222,216, and 11 bits hold integers only up to

2048. The constraint fails, so no overload is viable: "no matching function". It isn't a hard error because the
      constraint is checked after `method` and `valid_order`, so the table is only built for a method and order that
      exist.

</details>

<details><summary>9. In worked example 1, why is the final estimate 1.6e-13 when the best entry's own estimate was 1.5e-13?</summary>

The diagonal check: `|A[3][3] - A[5][5]|` = |-2.7e-15 - (-1.7e-13)|, about 1.6e-13, is larger, and `abs_error` is the
larger of the two.
</details>

<details><summary>10. In worked example 3, why did the second tableau start at 1/512 and not at 1/64?</summary>

The first tableau ended on a stall at the step 1/256. The action halves `s.h` only when the tableau continues, so
`s.h` still holds the smallest step tried, and `start_tableau` halves it: the restart is at 1/512. Restarting at half
the first step of the first tableau, 1/64, would evaluate again steps that are known to straddle the pole, and spend
levels of the budget on them.
</details>

<details><summary>11. Why is a derivative that is exactly 0 not flagged as untrusted, although its error estimate is far more than a quarter of |0|?</summary>

The untrusted test also needs `abs_error / 64 > best.floor`. For a zero derivative whose estimate is about the
rounding floor, the second condition fails and the result is accepted. Usually the tableau has already ended on
exact agreement (`change == 0`).
</details>

<details><summary>12. Why does <code>sum_fits</code> divide both operands by the radix?</summary>

Dividing by the radix only lowers the exponent, so it is exact, and two halves can't overflow when added. So
`a/2 + b/2 <= max/2` decides `a + b <= max` without ever forming `a + b`, which in constant evaluation would be a
compile error if it overflowed.
</details>

---

## Glossary

| Term                     | Meaning here                                                                                                |
|--------------------------|-------------------------------------------------------------------------------------------------------------|
| **node**                 | a point of a rule in units of the step: node `k` is `x + k h`                                               |
| **stencil**              | a rule with fixed nodes and weights, applied at one step                                                    |
| **rounding floor**       | the library's estimate of the rounding error of a value or an entry                                         |
| **level**                | one evaluation of the base rule at one step in Ridders' method: column 0 of a tableau row                   |
| **tableau, entry**       | Richardson's triangle of extrapolated values; an entry is one value in it                                   |
| **diagonal entry**       | the last entry of a row, the most extrapolated one                                                          |
| **stall**                | a level that doesn't improve the best error estimate; two in a row end a tableau                            |
| **resolution of x**      | the smallest step for which the rule's points are still distinct numbers                                    |
| **untrusted**            | a Ridders result with at most two correct bits by its own estimate, and an error far above rounding         |
| **restart**              | a new tableau with a smaller initial step, after a non-finite level or an untrusted result                  |
| **saturate**             | return `max` instead of overflowing; used for floors only                                                   |
| **constant evaluation**  | running code at compile time, in a `constexpr` or `static_assert` context                                   |
| **expression template**  | an object returned by `a + b` in Boost.Multiprecision that computes the sum only when converted to a number |
