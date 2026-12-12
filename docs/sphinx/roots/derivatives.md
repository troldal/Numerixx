# Give derivatives

Newton's method needs the derivative $f'$, and Halley's method, which also corrects for the curvature, needs $f''$ as
well. You can give them from `fn` itself, as separate functions, or numerically.
The examples use $f(x) = x^3 - 2x - 5$, with $f'(x) = 3x^2 - 2$ and $f''(x) = 6x$, and write `rt` for `nxx::roots`.

## From `fn` itself

Return the value and the derivatives together, as a `std::pair` (the value and $f'$) or a `std::tuple` (the value, $f'$
and $f''$); a `std::array` works too. One call then gives everything at a point, which suits a function whose value and
derivatives share work:

```{literalinclude} ../examples/roots_derivatives.cpp
:start-after: // <pair>
:end-before: // </pair>
:dedent:
```

For Halley's method, return a tuple with $f''$ as well:

```{literalinclude} ../examples/roots_derivatives.cpp
:start-after: // <tuple>
:end-before: // </tuple>
:dedent:
```

Newton's method takes 7 evaluations in the *bracket* $[2, 3]$ (an interval at whose ends $f$ has opposite signs) and 6
from the guess 2, and Halley's method 5 from 2; one evaluation gives the value and the derivatives.

Every element of the pair or tuple must be exactly the real type. A bare literal, as in `std::pair{f, 1}`, makes the
second element an `int`, and the call does not compile; write `1.0`. In a multiprecision type, name the element types,
`std::pair<T, T>`, so that each element is converted to the type ([Working with
Numerixx](../basics.md#multiprecision-types) says why).

## As separate functions

If you already have $f'$ as a function of its own, pass it after `fn`:

```{literalinclude} ../examples/roots_derivatives.cpp
:start-after: // <separate>
:end-before: // </separate>
:dedent:
```

Each function is then called once per point, and the result is the same as with the pair. For Halley's method, pass
$f''$ after $f'$.

## Numerically

When $f'$ has no formula you can write, {cpp:func}`nxx::deriv::derivative_of` turns `fn` into its numerical derivative,
a function you pass in the place of $f'$, in a bracket or from a guess. It needs `numerixx/deriv.hpp`:

```{literalinclude} ../examples/roots_derivatives.cpp
:start-after: // <numerical>
:end-before: // </numerical>
:dedent:
```

The default numerical derivative, a *central difference*, evaluates `fn` a small step to each side of the point, so
each point of Newton's method costs 3 calls of `fn`: 21 in $[2, 3]$ and 18 from the guess 2. The secant method, which
needs no derivative, makes 8 from 2: for a function of values only, it or Brent's method is usually cheaper.

For Halley's method, give $f''$ as `nxx::deriv::derivative_of<nxx::deriv::Central<2>, 2>(fn)` after $f'$. A point then
costs 6 calls of `fn`: the value, 2 for $f'$, and 3 for $f''$. That makes 30 from the guess 2 here.

`derivative_of` keeps its own copy of `fn`; [Its copy of `fn`](../deriv/derivative-of.md#its-copy-of-fn) says when
to pass `std::ref(fn)` instead.

Whichever way you give the derivatives, the bound on the result does not depend on them: `abs_error` bounds the distance
to a sign change of `fn`, which the method verifies with `fn`'s values alone. A poor derivative can cost evaluations, or
make a solve from a guess fail, but not make a root it returns less accurate. Near the edge of `fn`'s domain a
numerical derivative can fail ([Solve on a restricted
domain](restricted-domain.md#a-numerical-derivative-near-the-edge)).

The program needs:

```{literalinclude} ../examples/roots_derivatives.cpp
:start-after: // <includes>
:end-before: // </includes>
```
