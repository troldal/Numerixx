# Solving Kepler's equation

A planet moves around the sun on an ellipse, and its position at a given time follows from Kepler's equation, which
has no solution in closed form. This tutorial solves it from a bracket with Brent's method, checks the result, tries a
wrong bracket, and solves it again from a guess with Newton's method. [Roots of functions](index.md) gives the ideas.

## The equation

Two angles describe where the planet is. The *mean anomaly* $M$ grows uniformly with time, so it is what you know for a
given date. The *eccentric anomaly* $E$ gives the position on the ellipse, so it is what you want. For an orbit of
eccentricity $e$ (0 for a circle, close to 1 for a long thin ellipse) they are related by Kepler's equation:

$$E - e \sin E = M$$

Given $e$ and $M$, $E$ is a root of

$$f(E) = E - e \sin E - M$$

In code, $f$ is a lambda, `kepler`, that captures $e$ and $M$, so the solver sees a function of $E$ alone:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <function>
:end-before: // </function>
:dedent:
```

The program needs these headers, and writes `rt` for `nxx::roots`:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <includes>
:end-before: // </includes>
```

## A bracket, and the root in it

A *bracket* is an interval at whose ends the function has opposite signs, so that it crosses zero somewhere inside.
Kepler's equation gives one directly. It says $E - M = e \sin E$, and $|\sin E| \le 1$, so $E$ lies within $e$ of $M$:
in $[M - e, M + e]$. There is exactly one root there, because the slope of $f$, $1 - e \cos E$, is at least $1 - e > 0$:
$f$ increases everywhere, and crosses zero once.

Pass the function and the bracket to {cpp:func}`nxx::roots::solve`, with Brent's method as a template argument:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <bracket>
:end-before: // </bracket>
:dedent:
```

`solve` returns a `std::expected`, so the code tests `r` before reading it ([Working with
Numerixx](../basics.md#results)). The {cpp:struct}`nxx::roots::Root` holds `value`, the root, here
$E \approx 1.49870113351785$, and `abs_error`, a bound on its distance to the point where `kepler`, as computed, changes
sign. With the default tolerances that bound is a few units in the last place: here at most about $1.3 \times 10^{-15}$.

## Checking the result

For $e = 0.5$ and $M = 1$, $E$ is 1.4987011335178483140... (computed to 100 digits by an independent program). The
root's error lies in the last of a `double`'s 16 digits, so a reference rounded to a `double` would hide it. The program
therefore keeps the reference as the nearest `double` and the rest:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <reference>
:end-before: // </reference>
:dedent:
```

Print the actual error beside `abs_error`, and put $E$ back into the equation:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <check>
:end-before: // </check>
:dedent:
```

The actual error is within `abs_error`, give or take about $2 \times 10^{-16}$ from the rounding of `std::sin`, which
moves the computed $f$'s sign change: `abs_error` describes the function as computed. The residual, `kepler(E)`, is a
few times $10^{-15}$ at most. The digits printed for both differ between platforms, whose `std::sin` differ.

## When there is no sign change

What if the bracket is wrong? Give it $[2, 3]$, which lies above the root, so that $f$ is positive at both ends:

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <failure>
:end-before: // </failure>
:dedent:
```

The result now holds an error instead of a root, {cpp:enumerator}`nxx::roots::error::no_sign_change`, and the program
prints `no root: no_sign_change`: an error formats as its name. [Handle failures](handle-failures.md) shows how to
recover from one.

## From a guess, with Newton's method

Sometimes you have no bracket, only a guess. For Kepler's equation, $M$ itself is a good guess, since $E$ lies within
$e$ of it. Newton's method starts from a guess, but it needs the derivative,

$$f'(E) = 1 - e \cos E$$

Return the value and the derivative together from one lambda, as a `std::pair` of two `double`s ([Give
derivatives](derivatives.md) says why both must be `double`):

```{literalinclude} ../examples/roots_kepler.cpp
:start-after: // <newton>
:end-before: // </newton>
:dedent:
```

Newton's method steps from the guess along the tangent of $f$, to where the tangent crosses zero. As soon as $f$ has
opposite signs at two consecutive steps, the root is bracketed, and the method finishes inside that bracket. That is
why its result carries the same kind of bound as Brent's.

## Next

- [Choose a method](choose-a-method.md): the other methods, and when each does better than Brent's.
- [Give derivatives](derivatives.md): other ways to pass $f'$, including a numerical one.
- [Find a bracket](find-a-bracket.md): what to do when you have neither a bracket nor a good guess.
