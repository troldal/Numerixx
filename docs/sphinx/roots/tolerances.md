# Set tolerances

The default tolerances ask for the full precision of the type, whatever the size of the root. Change them for a root
near zero, which the defaults approach slowly, or for a root you need only to a few digits.

A method stops when the *bracket*, the interval around the root at whose ends `fn` has opposite signs, is narrow enough.
Two *tolerances* set that: `rel_tol`, which asks for a number of significant digits, and `abs_tol`, which asks for a
distance. At the current estimate $x$ of the root they add up to

$$\text{tol}(x) = \text{abs\_tol} + \text{rel\_tol}\,|x|$$

and the method stops once the bracket is at most $2\,\text{tol}(x)$ wide, or `fn` is exactly 0. Every result's
`abs_error` is at most $2\,\text{tol}$ at the root it returns. The default `abs_tol` is the type's smallest positive
number, and the default `rel_tol` twice its machine epsilon (the gap between 1 and the next number of the type): they
assume nothing about the scale of your problem.

You pass tolerances as a {cpp:struct}`nxx::roots::Criteria`, usually as a braced list after the start:
`rt::solve<rt::Brent>(fn, bracket, {.abs_tol = 1e-12})`, where `rt` is `nxx::roots`. The list converts to the type of
the bracket, so the same `double` values work for a multiprecision type.

```{note}
The defaults are also the minimum. A smaller tolerance is raised to the default, and gives the default result. A
negative tolerance, or one that is not finite, gives {cpp:enumerator}`nxx::roots::error::invalid_argument`.
```

## A root near zero: set `abs_tol`

With the defaults, a method must close in on a root's own scale before `rel_tol` can stop it. For a root near zero
that is a walk down through the powers of two: for the root of $x - 10^{-300}$ in $[0, 1]$, bisection takes 1049
evaluations, almost all spent getting near zero. If a distance of $10^{-12}$ from the root is close enough, say so:

```{literalinclude} ../examples/roots_tolerances.cpp
:start-after: // <near-zero>
:end-before: // </near-zero>
:dedent:
```

```{literalinclude} ../examples/roots_tolerances.cpp
:language: text
:start-after: near_zero_output = R"(
:end-before: )";
```

With `abs_tol = 1e-12` the same search takes 41 evaluations. The result is within $2 \times 10^{-12}$ of the root, which
for a root at $10^{-300}$ says only that it is near zero.

How far a method walks depends on `fn`. Brent's method reaches the root of $x - 10^{-300}$ in 3 evaluations, but on a
function that jumps at 0 it walks as bisection does: 1076 evaluations in $[-1, 2]$, where
{cpp:struct}`nxx::roots::AndersonBjorck` takes 51. In a multiprecision type the walk is far longer, about
$2 \times 10^9$ halvings in `cpp_bin_float_50`, so set `abs_tol` there whenever a root may lie near zero. From a
guess, an open method on a multiple root at 0, such as that of $x^3$, gives
{cpp:enumerator}`nxx::roots::error::not_converged` with the default `abs_tol`; setting `abs_tol` fixes that too.

```{note}
A root at exactly 0, where your function returns exactly 0, is found at once: a bracket that contains 0 inside it is
split there first.
```

## `abs_tol` acts at every magnitude

The absolute term is added everywhere, not only near zero. With `abs_tol = 1e-12`, a root at $10^{-9}$ is guaranteed
only to within about $2 \times 10^{-12}$, about three significant digits:

```{literalinclude} ../examples/roots_tolerances.cpp
:start-after: // <every-magnitude>
:end-before: // </every-magnitude>
:dedent:
```

```{literalinclude} ../examples/roots_tolerances.cpp
:language: text
:start-after: every_magnitude_output = R"(
:end-before: )";
```

Choose `abs_tol` from the scale of the roots you expect, not as an accuracy setting.

## Fewer digits for less work: `rel_tol`

A larger `rel_tol` asks for fewer significant digits, so the method stops earlier. The saving is large for bisection
and small for the interpolating methods, which gain digits quickly near the root:

```{literalinclude} ../examples/roots_tolerances.cpp
:start-after: // <fewer-digits>
:end-before: // </fewer-digits>
:dedent:
```

```{literalinclude} ../examples/roots_tolerances.cpp
:language: text
:start-after: fewer_digits_output = R"(
:end-before: )";
```

With `rel_tol = 1e-6`, bisection on $x^2 - 2$ over $[1, 2]$ takes 21 evaluations instead of 52, and the result is within
a relative $2 \times 10^{-6}$ (that is, $2\,\text{rel\_tol}$) of $\sqrt 2$.

The program needs:

```{literalinclude} ../examples/roots_tolerances.cpp
:start-after: // <includes>
:end-before: // </includes>
```
