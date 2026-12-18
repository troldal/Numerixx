# Handle failures

A derivative can fail outright, when `fn` returns NaN where a method needs a value. It can also return a number that is
not accurate enough; for the Ridders methods, the error estimate tells you.

## When there is no derivative

A failed call returns a `std::expected` holding a {cpp:struct}`nxx::deriv::Failure` instead of an
{cpp:struct}`nxx::deriv::Estimate`. [Working with Numerixx](../basics.md#results) shows how to test the result, and why
to test for success rather than for a particular error. The failure's `reason` is one of the three values of
{cpp:enum}`nxx::deriv::error`:

- {cpp:enumerator}`nxx::deriv::error::non_finite`: `fn` returned NaN or an infinity where the method needed a value, or
  an intermediate value would overflow. A stencil, a fixed formula such as `Central<2>`, fails as soon as one of its
  points gives such a value. The Ridders methods (`Ridders`, `ForwardRidders`, `BackwardRidders`) first restart with
  smaller steps, and fail only when no step they try avoids the bad points. The usual cause is a point outside `fn`'s
  domain: use a one-sided method there ([Near the edge of a domain](one-sided.md)).
- {cpp:enumerator}`nxx::deriv::error::invalid_argument`: the call was refused before `fn` was called. `x` was not
  finite, or the step was not usable: not positive and finite, too large for `x`, or below its resolution, where the
  method's points round to the same number, as they do for $h = 10^{-300}$ at 1.
- {cpp:enumerator}`nxx::deriv::error::not_converged`: a Ridders method reached only an estimate that it does not
  trust. The failure's `best` holds that estimate ([A result that is not accurate
  enough](#a-result-that-is-not-accurate-enough)).

Here the central difference's points reach below 0, where $\sqrt x$ is NaN:

```{literalinclude} ../examples/deriv_handle_failures.cpp
:start-after: // <failure>
:end-before: // </failure>
:dedent:
```

```{literalinclude} ../examples/deriv_handle_failures.cpp
:language: text
:start-after: failure_output = R"(
:end-before: )";
```

A wrong but finite value is not detected at all ([A formula that goes
on](one-sided.md#a-formula-that-goes-on)).

## A result that is not accurate enough

Before you use a result of the Ridders methods, compare its estimate, `abs_error`, with the accuracy you need: here, a
relative error of $10^{-8}$. The test also checks that there is an estimate, since the stencils leave it empty:

```{literalinclude} ../examples/deriv_handle_failures.cpp
:start-after: // <trust>
:end-before: // </trust>
:dedent:
```

```{literalinclude} ../examples/deriv_handle_failures.cpp
:language: text
:start-after: trust_output = R"(
:end-before: )";
```

The derivative of $\sqrt x$ at $10^{-11}$ is $1.581 \times 10^5$. The function changes on the scale of $10^{-11}$, far
below the step `ForwardRidders` starts from, $1/32$. Its result is 7% off, and its estimate says that it is nowhere
near $10^{-8}$. With a step on the function's own scale ([Choose a step](step.md)), $x/8$, the result is good to
about 12 digits.

Closer still, at $10^{-12}$, the method gives up: the call fails with `not_converged`. The failure's `best` holds the
estimate it reached, 70% off, with an `abs_error` of at least a quarter of the value. The result at $10^{-11}$ was
returned as a success, so test against the accuracy you need.

```{note}
Where the derivative is near 0, compare `abs_error` with a scale of your own rather than with the value. And the
estimate assumes that `fn` is accurate to about the type's epsilon. A less accurate `fn`, such as a solve to a loose
tolerance, interpolated data, or a formula that cancels, such as $1 - x^2$ near 1, can make it too small: compare the
results at two steps, or of two methods.
```

The program needs:

```{literalinclude} ../examples/deriv_handle_failures.cpp
:start-after: // <includes>
:end-before: // </includes>
```
