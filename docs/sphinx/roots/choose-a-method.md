# Choose a method

Brent's method is the one to start with, but another method can do better. Which one depends on three things: what you
start from, whether you can compute the derivative, and how much one *evaluation*, one call of `fn`, costs. A *bracket*
is an interval at whose ends `fn` has opposite signs, and a *bracketing method* keeps one and shrinks it; a *guess* is
a starting point.

## From what you have to a method

```{tabularcolumns} \Y{0.3}\Y{0.33}\Y{0.37}
```

| You have | Use | Why |
|---|---|---|
| A bracket, and `fn`'s values only | {cpp:struct}`nxx::roots::Brent` | The recommended method: fast on a smooth `fn`; at worst about the square of bisection's count |
| A bracket, and a worst case to bound | {cpp:struct}`nxx::roots::Toms748` | The algorithm of Alefeld, Potra and Shi: about Brent's cost, with at most about 4 evaluations per halving of the bracket |
| A bracket, `fn` strongly curved near one end (a logarithm, $1/x$), or a sign change at 0 | {cpp:struct}`nxx::roots::AndersonBjorck` | Far fewer evaluations than Brent's method there |
| A bracket, and a rough `fn`, a count you must predict, or a root of odd [multiplicity](#multiple-roots) | {cpp:struct}`nxx::roots::Bisection` | One bit per evaluation, whatever `fn` is |
| A guess, and $f'$ (and $f''$) cheap to compute | {cpp:struct}`nxx::roots::Newton` (or {cpp:struct}`nxx::roots::Halley`) | Fewest evaluations from a good guess |
| A guess, and `fn`'s values only | {cpp:struct}`nxx::roots::Secant` | No derivative needed |
| A guess far from the root, or none | {cpp:func}`nxx::roots::search`, then a bracketing method | See [Find a bracket](find-a-bracket.md) |

Bisection takes the midpoint of the bracket; the other bracketing methods *interpolate*, fitting a line or curve through
the points so far and stepping to its zero, which gains digits much faster on a smooth `fn`.

Newton's and Halley's methods take a bracket too, which then guards their steps ([Solve on a restricted
domain](restricted-domain.md#prefer-a-bracket)). If `fn` gives only values, prefer Brent's method or the secant method
to Newton's method with a numerical derivative, which costs several calls of `fn` per point ([Give
derivatives](derivatives.md#numerically)).

```{note}
The other methods are for teaching: {cpp:struct}`nxx::roots::Ridders`, {cpp:struct}`nxx::roots::RegulaFalsi`,
{cpp:struct}`nxx::roots::Illinois` and {cpp:struct}`nxx::roots::Steffensen`. Each is beaten on the
[costs table](costs.md), except Ridders' method on $x^{20} - 1$: 18 evaluations, where Brent's method takes 19.
```

## Multiple roots

A root $r$ has *multiplicity* $m$ when $f$ behaves near it like $c\,(x - r)^m$ with $c \ne 0$. At a root of odd
multiplicity, such as that of $(x - 1)^3$, $f$ still changes sign, but it is so flat that the interpolating methods lose
their speed: Brent's method needs 156 evaluations on it, where bisection needs 54 ([costs](costs.md)). Use bisection
there.

A root of even multiplicity, such as that of $(x - 1)^2$, is one where `fn` touches zero without crossing it. No
bracket shows it, and the methods find it only where `fn` happens to evaluate to exactly 0.

## Measure the cost on your own function

The table is a guide; your own `fn` decides. To count evaluations, wrap `fn` in a lambda that increments a counter
(the examples write `rt` for `nxx::roots`):

```{literalinclude} ../examples/roots_choose_a_method.cpp
:start-after: // <count>
:end-before: // </count>
```

Then run each candidate method on your `fn` and bracket. Here the function is $x^3 - 2x - 5$, on $[2, 3]$:

```{literalinclude} ../examples/roots_choose_a_method.cpp
:start-after: // <compare>
:end-before: // </compare>
:dedent:
```

```{literalinclude} ../examples/roots_choose_a_method.cpp
:language: text
:start-after: output = R"(
:end-before: )";
```

Bisection pays about one evaluation per binary digit of the root; the interpolating methods need about a sixth as many
here.

The program needs:

```{literalinclude} ../examples/roots_choose_a_method.cpp
:start-after: // <includes>
:end-before: // </includes>
```
