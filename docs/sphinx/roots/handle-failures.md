# Handle failures

A solve can fail. The *bracket*, the interval at whose ends `fn` should have opposite signs, may show no sign change;
`fn` may return NaN; Newton's method may wander off. A solve can also succeed at a *pole*, a point where $f$ grows
without bound, instead of a root. [Working with Numerixx](../basics.md#results) says how to test a `std::expected`.

## What each error means

A failed solve holds a {cpp:struct}`nxx::roots::Failure`. Its `best` is a `std::optional` of a
{cpp:struct}`nxx::roots::Root`: a point and, unless the bracket's width overflows, a bound on its distance to a sign
change. It is filled where the solve had found one before it failed: in a bracket, after any failure but
`no_sign_change`, `invalid_argument` and `fn` not finite at an end; from a guess, once two points showed one. The bound
can be far wider than you asked for: test `best`, and compare its `abs_error` with the accuracy you need. The failure's
`reason` is one of these values, or `invalid_step` ([A method of your own](method-of-your-own.md#what-solve-checks)):

- {cpp:enumerator}`nxx::roots::error::no_sign_change`: `fn` has the same sign at both ends of the bracket. Widen it, or
  [search for one](find-a-bracket.md); if `search` fails too, `fn` may not change sign at all ([Multiple
  roots](choose-a-method.md#multiple-roots)).
- {cpp:enumerator}`nxx::roots::error::non_finite`: a value was not finite, most often `fn` outside its *domain*, the
  part of the line where it is defined ([Solve on a restricted domain](restricted-domain.md)).
- {cpp:enumerator}`nxx::roots::error::not_converged`: an *open method*, one that steps from a *guess* (a starting
  point), found no root. Its steps [cycled](#watch-the-steps) or diverged, it met [a multiple root
  at 0](tolerances.md#a-root-near-zero-set-abs_tol), its derivative [was 0](../basics.md#composing-steps), or a
  numerical derivative failed near [the edge of the domain](restricted-domain.md#a-numerical-derivative-near-the-edge).
  Give it a bracket instead.
- {cpp:enumerator}`nxx::roots::error::invalid_argument`: the call was refused before `fn` was called. The bracket or
  the guess was not finite, or [a tolerance](tolerances.md) was negative or not finite. Correct the call.

## Recover by trying something else

Here Newton's method from the guess 0 cycles on $x^3 - 2x + 2$, so it gives `not_converged`, and `or_else` ([Working
with Numerixx](../basics.md#composing-steps)) runs the fallback: a search for a bracket from the same guess, then
Brent's method in it:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <recover>
:end-before: // </recover>
:dedent:
```

`fdf` returns the value and the derivative, for Newton's method; `search` and Brent's method use only the value. To end
with a number, report any error and fall back on NaN:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <react>
:end-before: // </react>
:dedent:
```

```{literalinclude} ../examples/roots_handle_failures.cpp
:language: text
:start-after: react_output = R"(
:end-before: )";
```

The recovery worked: the program prints only the root.

## Watch the steps

To see why a method fails, pass `observer(o)` before `fn`: `o` is called with each {cpp:struct}`nxx::roots::Step`,
whose `point` is the method's estimate of the root. Here is Newton's method from 0 again, its first six points printed:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <observe>
:end-before: // </observe>
:dedent:
```

```{literalinclude} ../examples/roots_handle_failures.cpp
:language: text
:start-after: observe_output = R"(
:end-before: )";
```

The points go from 0 to 1 and back, so no two show a sign change, and the solve runs out of steps. An observed solve
computes exactly what an unobserved one does.

## Check for a pole

At a pole $f$ can jump between large values of opposite signs, as $1/x$ does at 0. That is a sign change, so a solve
may return the pole as a root. `abs_error` still holds: the sign change is real, but of the wrong kind.

$|f|$ at the result alone does not tell them apart, but how it changes nearby usually does: away from a root $|f|$
grows, away from a pole it falls. So compare $|f|$ at the result with $|f|$ a little to each side:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <pole-test>
:end-before: // </pole-test>
```

Here $1/(x - 1/3)$ changes sign at its pole, and Brent's method returns it:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <pole>
:end-before: // </pole>
:dedent:
```

```{literalinclude} ../examples/roots_handle_failures.cpp
:language: text
:start-after: pole_output = R"(
:end-before: )";
```

The test is a heuristic: where `fn` cancels near the result, as the written-out cubic of [Roots of
functions](index.md#what-you-get-back) does, its three values are mostly rounding.

```{note}
A method's point exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result, unless the
bracket already meets the tolerance.
```

The program needs:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <includes>
:end-before: // </includes>
```
