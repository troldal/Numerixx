# Solve on a restricted domain

Many functions are defined only on part of the line, their *domain*: a logarithm for $x > 0$, a physical model only
where its quantities make sense. Outside it, `fn` gives NaN or a number that means nothing, and a solve can fail or
return a point that is no solution. Numerixx takes a value of `fn` that is not finite to mean a point outside the
domain: `search` steps back towards the last point where `fn` was finite, and `solve` normally stops with an error.

## Return NaN outside the domain

If `fn`'s formula gives finite numbers outside its domain, make `fn` return NaN there: a method takes finite numbers
at their word.

Van der Waals' equation of state gives the pressure of a real gas from its *molar volume* $v$, the volume one mole of
it fills:

$$p(v) = \frac{RT}{v - b} - \frac{a}{v^2}$$

Here $b$, the *co-volume*, is the volume of the molecules themselves, so no gas has $v \le b$. The formula still gives
finite pressures for $v < b$, and has a *pole* at $b$, where it grows without bound. To find the volume of carbon
dioxide at 280 K and 4 MPa, solve $p(v) - 4\,\text{MPa} = 0$, which has one root here, with NaN for $v \le b$:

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

From $10^{-4}$ the search meets NaN on the lower side and finds no sign change there; on the upper side it finds a
*bracket*, an interval at whose ends `fn` has opposite signs, around the root, after 29 evaluations. Without the NaN,
the same code brackets the pole at $b$, where the formula changes sign, and returns $v = b$: a volume no gas can have.

## Prefer a bracket

A bracketing method never leaves its bracket: once the bracket lies inside the domain, every point the method evaluates
does too. Newton's method in a bracket is guarded the same way: a step that would leave the bracket becomes a bisection
step. Only a numerical derivative [reaches outside](#a-numerical-derivative-near-the-edge). An *open method*, one that
steps from a guess, goes wherever its formula points, and the first value that is not finite ends the solve with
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

Newton's first step overshoots: from 20 it lands at $-19.9$, where the logarithm is NaN. A search and Brent's method
from the same guess find $e$. When an open method returns `non_finite`, search for a bracket instead.

## A numerical derivative near the edge

The numerical derivative from {cpp:func}`nxx::deriv::derivative_of` evaluates `fn` a small step to each side of $x$.
Near the edge of the domain those points can fall outside it, and the derivative fails. In a bracket, Newton's method
then takes a bisection step and still converges; from a guess it ends with
{cpp:enumerator}`nxx::roots::error::not_converged`. Here the root is $10^{-12}$ and the derivative's step, about
$6 \times 10^{-6}$, reaches past 0:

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

A one-sided difference, `nxx::deriv::Forward<2>`, evaluates `fn` only at $x$ and above it (`Backward<2>` is its
mirror), so it does not fail. But its value here is millions of times too small, so Newton's first step is far too
long. From below the root the step goes up across it, and the solve finishes between the two points:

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

From a guess above the root the step goes down, and can leave the domain: from $2 \times 10^{-12}$ this solve fails with
`non_finite`, and so does the one on $\sqrt x - 10^{-6}$. In a bracket both converge.

The program needs:

```{literalinclude} ../examples/roots_restricted_domain.cpp
:start-after: // <includes>
:end-before: // </includes>
```
