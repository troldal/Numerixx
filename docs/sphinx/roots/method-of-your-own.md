# A method of your own

When none of the library's methods is the one you need, write your own.
A method is a type that takes one step at a time and reports a {cpp:struct}`nxx::roots::Step` after each: two points,
the values of $f$ there, and its estimate of the root, its *point*. `solve` checks each report, decides when to stop and
forms the bound, so your method gets the library's checks and guarantee. A
{cpp:concept}`nxx::roots::bracketing_method` starts from a *bracket*, an interval at whose ends $f$ has opposite signs;
an {cpp:concept}`nxx::roots::open_method` starts from a guess.

## A bracketing method

The Pegasus method is false position, the zero of the line through the bracket's ends, with a twist: when the same end
is kept twice, its value of $f$ is scaled down, so that the line tilts and the next point lands on the other side of
the root. Here it is, with one parameter, `inside` (the examples write `rt` for `nxx::roots`):

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:start-after: // <pegasus>
:end-before: // </pegasus>
:dedent:
```

A method has two `const` members. `start` receives the bracket as {cpp:struct}`nxx::roots::Start`, already checked and
in order, and returns a state of the method's own type, holding the `Step` so far. `advance` takes one step, here one
evaluation of `fn`, and updates `state.step`; it takes the state by non-const reference, since a copy would never
change. Both receive the caller's {cpp:struct}`nxx::roots::Tolerance`: `tol.at(x)` is $\text{tol}(x)$, the resolution
the caller asked for at $x$ ([Set tolerances](tolerances.md)). The `static_assert` checks the type against the concept
where it is defined.

The report holds the true values of $f$, never the scaled ones, and the sign test compares signs rather than
multiplying values, which could underflow; the program's comments explain the rest of its arithmetic.

## Calling it

Name the method as a template argument, or, to set a parameter, pass it as a value, first. Here on Wallis's cubic
$x^3 - 2x - 5$ over $[2, 3]$, beside the library's `AndersonBjorck`:

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:start-after: // <call>
:end-before: // </call>
:dedent:
```

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:language: text
:start-after: call_output = R"(
:end-before: )";
```

All three find the root to a few units in the last place. With `inside = 0`, the textbook method, Pegasus takes 33
evaluations instead of 10: after nine, its lower end is the `double` just below the root, and only the midpoint
fallback narrows the bracket, by half each time. A point kept $\text{tol}(x)$ inside the ends lands across the root
instead, and the bracket closes at once. That is the first rule for
convergence: `solve` cannot check it, but every library method keeps it.

## What `solve` checks

After the start and after every step, `solve` checks the report: its numbers finite, the point between the two ends,
the ends inside the bracket `start` received, a sign change between them or $f$ exactly 0 at the point, and each
bracket nested in the last. A report that breaks one of these ends the solve with
{cpp:enumerator}`nxx::roots::error::invalid_step`, which says the method, not the function, is at fault, or with
`non_finite` for a number that is not finite. Your method's own `non_finite` and `not_converged` pass through; any
other reason it returns gives `invalid_step`. The reference entry of {cpp:concept}`nxx::roots::bracketing_method`
states the contract in full.

## An open method

Chebyshev's method steps from a guess with $f$, $f'$ and $f''$: Newton's step with a correction for the curvature, as
Halley's is. Like the library's open methods, it continues as Brent's method once two iterates show a sign change, and
holds Brent's state in its own, {cpp:type}`nxx::roots::bracketing_state_t` of `Brent`:

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:start-after: // <chebyshev>
:end-before: // </chebyshev>
:dedent:
```

`values = 3` says how many values the method needs from `fn` at a point. `solve` then accepts the derivatives as
separate callables, as it does for `Halley`, or one `fn` returning the three values, which a method given as a value
or [an observer](handle-failures.md#watch-the-steps) needs:

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:start-after: // <open-call>
:end-before: // </open-call>
:dedent:
```

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:language: text
:start-after: open_output = R"(
:end-before: )";
```

Chebyshev's method costs what Halley's does. Without its minimum step, `min_step = 0`, its iterates approach the root
from below and never cross it, so no two show a sign change. `solve` counts such steps, and at its cap, 4 times the
bits of the type (212 for a `double`), returns `not_converged`: the guess and 212 steps, 213 evaluations. That is the
second rule: from a guess, steps of at least $\text{tol}(x)$, so that an iterate next to the root steps across it. The
reference entry of {cpp:concept}`nxx::roots::open_method` states the rest.

The program needs:

```{literalinclude} ../examples/roots_method_of_your_own.cpp
:start-after: // <includes>
:end-before: // </includes>
```
