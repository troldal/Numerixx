# Roots of functions

Many problems end in an equation that has to be solved numerically: the position of a planet at a given time, the volume
of a gas at a given pressure. Each can be written as $f(x) = 0$, and a solution is a *root* of $f$. `nxx::roots` finds
one for a function of one real variable. You give it the function, as any callable, and a place to start; it gives back
the root and a bound on its error. This chapter assumes you know C++, what a root of an equation is, and the
conventions of [Working with Numerixx](../basics.md); it explains the numerical analysis you need.

## Two ways to start

The surest start is a *bracket*: an interval $[a, b]$ at whose ends $f$ has opposite signs. If $f$ is continuous, it
must cross zero inside, so the bracket holds a root. A *bracketing method* keeps such an interval at every step and
shrinks it, so it always ends at a sign change of $f$. Bisection halves the bracket with every evaluation of `fn`.
Brent's method, the one to start with, *interpolates*: it fits a curve through the last few points and steps to where
the curve crosses zero. It falls back on bisection whenever that step would leave the bracket or not shrink it fast
enough.

```{eval-rst}
.. plot:: plots/roots_closing_in.py
   :alt: On a logarithmic axis against the number of evaluations of fn, the width of the bracket for bisection falls
         in a straight line, halving at every evaluation, from 1 at the second evaluation to 8.9e-16 at the 52nd. For
         Brent's method it falls from 1 to below 1e-15 in 9 evaluations; it stays almost level from the fifth
         evaluation to the sixth, then drops more than 10,000-fold at the seventh.
   :caption: The width of the bracket after each evaluation of ``fn``, for bisection and Brent's method on
             :math:`x^2 - 2` over :math:`[1, 2]`.
```

In the figure, bisection gains one binary digit per evaluation whatever $f$ is, and needs 52 evaluations to reach full
precision in a `double`. Brent's method gains many digits per step once the bracket is small, and needs 9; a step can
land next to the end it replaces and narrow the bracket little, as its sixth does, but the next makes up for it.

Here is Brent's method on that problem; the examples write `rt` for `nxx::roots`:

```{literalinclude} ../examples/roots_overview.cpp
:start-after: // <brent>
:end-before: // </brent>
:dedent:
```

```{literalinclude} ../examples/roots_overview.cpp
:language: text
:start-after: brent_output = R"(
:end-before: )";
```

The root is $\sqrt 2$ to within one unit in the last place. If the bracket holds several roots you get one of them, and
a pole changes sign like a root ([Handle failures](handle-failures.md#check-for-a-pole) shows how to tell).

Often you know only roughly where the root is. Then start from a *guess* with an *open method*, such as Newton's method,
which also needs the derivative $f'$. Near a root it is very fast; far from one it can wander. Numerixx's open methods
finish inside the first sign change their steps cross, so a root they return carries the same guarantee. Unlike a
bracketing method they can fail, and the sign change they find need not be the one nearest your guess.

With neither a bracket nor a good guess, `search` looks outward from a rough guess until $f$ changes sign, and returns
that bracket for `solve` ([Find a bracket](find-a-bracket.md)).

Every method is called the same way, `solve<Method>(fn, start)`, where the start is a `Bracket` or a guess, in any real
type ([Working with Numerixx](../basics.md#real-types)).

## What you get back

A solve returns a `std::expected`: a root, or the reason it found none. The root has two members: `value`, and
`abs_error`, a *bound* on its distance to a point where $f$, *as your program computes it*, changes sign. With the
default tolerances the bound is a few units in the last place: for a `double`, a relative error of at most about
$10^{-15}$. Where `fn` is exactly 0, `abs_error` is the tolerance there, not 0: such a point is only as good as `fn`.

Rounding in `fn` moves its sign change away from the exact root, by about `fn`'s rounding error divided by its slope,
and no method can see that. For Kepler's equation in the [tutorial](tutorial.md) the shift is about $2 \times 10^{-16}$.
Where the terms of $f$ cancel near the root, it can be far larger, as for $(x - 1)^3$ written out:

```{eval-rst}
.. plot:: plots/roots_cancellation.py
   :alt: Against x - 1 from -1e-5 to 1e-5, at 201 points, the product (x - 1)^3 is a smooth curve through 0 at 1 that
         changes sign once. The values of the written-out form, all whole multiples of 1.1e-16, scatter around it:
         35 are exactly 0, they change sign 31 times, and the farthest zero or wrong sign lies more than 4e-6 from 1.
   :caption: The computed values of :math:`(x - 1)^3` near its root 1, written out as :math:`x^3 - 3x^2 + 3x - 1` by
             Horner's rule and as a product, in units of :math:`10^{-16}`.
```

The product's values lie on one smooth curve through 0 at 1. The written-out form's values are 0 or a few multiples of
$1.1 \times 10^{-16}$ of either sign, changing sign 31 times in the figure: the terms near 1 cancel, and their rounding
outweighs $(x - 1)^3$ anywhere within about $7 \times 10^{-6}$ of 1. Brent's method on each, over $[0, 3]$:

```{literalinclude} ../examples/roots_overview.cpp
:start-after: // <cubic>
:end-before: // </cubic>
:dedent:
```

```{literalinclude} ../examples/roots_overview.cpp
:language: text
:start-after: cubic_output = R"(
:end-before: )";
```

On the written-out form it lands $4 \times 10^{-6}$ from 1, where the computed value is exactly 0, and returns the
tolerance there: a statement about $f$ as computed, not about the root. The product's root is within its bound of 1.
When a root matters to many digits, write $f$ so that it does not cancel near the root.

## Tutorial

```{toctree}
:maxdepth: 1

tutorial
```

## Guide

Start with [Choose a method](choose-a-method.md).

```{toctree}
:maxdepth: 1

choose-a-method
tolerances
find-a-bracket
restricted-domain
derivatives
other-types
handle-failures
method-of-your-own
```

## Reference

```{toctree}
:maxdepth: 1

costs
reference
```
