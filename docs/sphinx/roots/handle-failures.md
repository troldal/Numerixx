# Handle failures

A solve can fail: the *bracket*, the interval at whose ends `fn` should have opposite signs, may hold no sign change;
Newton's method may wander off; `fn` may return NaN. A solve can also succeed at a pole instead of a root. This section
says what each error means and what to try next, and how to tell a pole from a root. [Working with
Numerixx](../basics.md#results) says how to test a `std::expected` and chain steps on it.

## What each error means

A failed solve holds a {cpp:struct}`nxx::roots::Failure`. Its `reason` is one of these values. Where the solve had a
bracket, its `best` holds the best point reached, with a bound on its distance to the sign change.

- {cpp:enumerator}`nxx::roots::error::no_sign_change`: `fn` has the same sign at both ends of the bracket. Widen it, or
  [search for one](find-a-bracket.md); if `search` itself fails, `fn` may not change sign at all ([Multiple
  roots](choose-a-method.md#multiple-roots)).
- {cpp:enumerator}`nxx::roots::error::not_converged`: an *open method*, one that starts from a guess, found no root.
  Its steps cycled or diverged; its derivative was 0 or, numerically, failed near [the edge of the
  domain](restricted-domain.md#a-numerical-derivative-near-the-edge); or it ran out of steps, as on a multiple root at
  0 ([Set tolerances](tolerances.md#a-root-near-zero-set-abs_tol)). Give it a bracket instead.
- {cpp:enumerator}`nxx::roots::error::non_finite`: a value was not finite, most often `fn` outside its domain ([Solve
  on a restricted domain](restricted-domain.md)).
- {cpp:enumerator}`nxx::roots::error::invalid_argument`: the call was refused before `fn` was called. A start was not
  finite, or a tolerance was negative or not finite. Correct the call.

## Recover by trying something else

`or_else` runs a fallback only when the step before it failed. Here Newton's method from the guess 0 cycles on
$x^3 - 2x + 2$, so it gives `not_converged`. The fallback searches for a bracket from the same
guess and solves in it with Brent's method (`rt` is `nxx::roots`):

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

The recovery worked, so the program prints only the root.

## Watch the steps

To see why a method fails, pass `observer(o)` before `fn`: `o` is called with each {cpp:struct}`nxx::roots::Step`,
whose `point` is the method's latest estimate. Here Newton's method from 0 again, printing its first six steps:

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

Its estimates go from 0 to 1 and back, so no two show a sign change, and after 213 steps the solve gives up with
`not_converged`. An observed solve computes exactly what an unobserved one does.

## Check for a pole

A *pole* is a point where $f$ grows without bound, as $1/x$ does at 0. Where $f$ jumps between large values of opposite
signs, it changes sign, and a bracketing method may return the pole as a root. `abs_error` is still true: the result is
close to a sign change of `fn`, of the wrong kind.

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

The test is a heuristic: where `fn` loses most of its digits to cancellation near the result, as the written-out cubic
of [Roots of functions](index.md#what-you-get-back) does, the three values are mostly rounding.

```{note}
A point that lands exactly on a pole, where `fn` is infinite, gives `non_finite` instead of a result.
```

The program needs:

```{literalinclude} ../examples/roots_handle_failures.cpp
:start-after: // <includes>
:end-before: // </includes>
```
