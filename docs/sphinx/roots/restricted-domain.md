# Solve on a restricted domain

Many functions are defined only on part of the line, their *domain*: a logarithm for $x > 0$, a physical model only
where its quantities make sense. Outside it, `fn` gives NaN or a number that means nothing, and a solve can fail or
return a point that is no solution. Numerixx reads a value of `fn` that is not finite as a sign that the point lies
outside the domain: `search` steps back towards the last point where `fn` was finite, and `solve` stops with an error.

## Return NaN outside the domain

If `fn`'s formula gives finite numbers outside its domain, make `fn` return NaN there. Otherwise a method takes those
numbers at their word, and may return a root, or a pole, that is no solution.

Van der Waals' equation of state is an example. It gives the pressure of a real gas from its *molar volume* $v$, the
volume one mole of it fills:

$$p(v) = \frac{RT}{v - b} - \frac{a}{v^2}$$

Here $b$, the *co-volume*, is the volume of the molecules themselves, so no gas has $v \le b$; but the formula gives
finite pressures below $b$, and has a pole at $b$. To find the volume of carbon dioxide at 280 K and 4 MPa, solve
$p(v) - 4\,\text{MPa} = 0$, with NaN below $b$ (the examples write `rt` for `nxx::roots`):

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <nan>
:end-before: // </nan>
:dedent:
```

```{literalinclude} ../examples/roots_restricted_domain.cpp
:language: text
:start-after: nan_output = R"(
:end-before: )";
```

From $10^{-4}$ the search meets NaN below, finds no sign change towards the edge, and finds the root's bracket above,
after 29 evaluations in all. Without the NaN, the same code brackets the pole at $b$, where the formula changes sign,
and returns $v = b$: a volume at which the gas cannot exist.

```{note}
At 280 K van der Waals' equation can have three roots at a given pressure, and a search returns the first sign change
it meets; at 4 MPa it has one.
```

## Prefer a bracket

A bracketing method keeps the root in a *bracket*, an interval at whose ends `fn` has opposite signs, and never leaves
it: once the bracket lies inside the domain, every point the method evaluates does too. Newton's method in a bracket is
safeguarded the same way: a step that would leave the bracket is replaced by bisection. An open method from a guess
steps wherever its formula points, and the first value that is not finite ends the solve with
{cpp:enumerator}`nxx::roots::error::non_finite`. Here is Newton's method on $\ln x - 1$, whose root is $e$, from the
guess 20:

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <leave>
:end-before: // </leave>
:dedent:
```

```{literalinclude} ../examples/roots_restricted_domain.cpp
:language: text
:start-after: leave_output = R"(
:end-before: )";
```

Far from the root the logarithm is flat, so Newton's first step overshoots: from 20 it lands at $-19.9$, where the
logarithm is NaN. A search and Brent's method from the same guess find $e$. When an open method returns `non_finite`,
search for a bracket instead.

## A numerical derivative near the edge

{cpp:func}`nxx::deriv::derivative_of` turns `fn` into its numerical derivative, which evaluates `fn` a small step away
from $x$ on each side. Near the edge of the domain those points can fall outside it, even when $x$ is inside, and the
derivative fails. In a bracket, Newton's method then takes a bisection step and still converges; from a guess it ends
with {cpp:enumerator}`nxx::roots::error::not_converged`. Here the root is $10^{-12}$ and the numerical derivative's
step, about $6 \times 10^{-6}$, reaches below 0:

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <stencil>
:end-before: // </stencil>
:dedent:
```

```{literalinclude} ../examples/roots_restricted_domain.cpp
:language: text
:start-after: stencil_output = R"(
:end-before: )";
```

A one-sided difference, `nxx::deriv::Forward<2>`, evaluates `fn` only at $x$ and above it (`Backward<2>` only below).
It works where `fn` is tame near the edge, as $\ln(x / 10^{-12})$ is:

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <one-sided>
:end-before: // </one-sided>
:dedent:
```

```{literalinclude} ../examples/roots_restricted_domain.cpp
:language: text
:start-after: one_sided_output = R"(
:end-before: )";
```

Where `fn` changes fast near the edge, its slope can be far off, and Newton's step can leave the domain: on
$\sqrt x - 10^{-6}$ from $2 \times 10^{-12}$ the solve fails with `non_finite`, while the same solve in the bracket
$[0, 10^{-11}]$ converges. Where you have a bracket, use it.

The program needs:

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <includes>
:end-before: // </includes>
```
