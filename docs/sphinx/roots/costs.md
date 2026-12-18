# nxx::roots: evaluations per method

How many times each method calls `fn` for full precision in `double`, with the default tolerances, on five functions.
[Choose a method](choose-a-method.md) turns the counts into advice, and shows how to measure your own `fn`.

For Newton's and Halley's methods, one call includes the derivatives. "Newton, numerical" takes $f'$ from
{cpp:func}`nxx::deriv::derivative_of`, counting every call of `fn`.

The counts are from independent implementations; `docs/sphinx/examples/roots_costs.cpp` asserts each. Another form of
the function, fused arithmetic, or a library function in `fn` can change them by a few ([Working with
Numerixx](../basics.md#compile-time)).

## From a bracket

% Twelve columns fit the printed line only in a smaller type with less padding (PHASE6_PLAN.md, step 3).

```{raw} latex
\begingroup\footnotesize\setlength{\tabcolsep}{3pt}
```

```{tabularcolumns} \Y{0.105}\Y{0.085}\Y{0.08}\Y{0.07}\Y{0.09}\Y{0.1}\Y{0.075}\Y{0.075}\Y{0.085}\Y{0.07}\Y{0.065}\Y{0.1}
```

| $f$ | Bracket | Bisection | Brent | Toms748 | AndersonBjorck | Ridders | Illinois | RegulaFalsi | Newton | Halley | Newton, numerical |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $x^2 - 2$ | [1, 2] | 52 | 9 | 9 | 9 | 12 | 11 | 20 | 8 | 6 | 24 |
| $x^3 - 2x - 5$ | [2, 3] | 51 | 8 | 9 | 9 | 14 | 10 | 23 | 7 | 6 | 21 |
| $x^{20} - 1$ | [0, 5] | 55 | 19 | 21 | 30 | 18 | 30 | 45 | 11 | 11 | 33 |
| $(x - 1)^3$ | [0, 3] | 54 | 156 | 149 | 152 | 86 | 148 | 145 | 91 | 54 | 549 |
| $1/x - 1$ | [0.5, 3] | 54 | 11 | 6 | 5 | 12 | 12 | 25 | 9 | 6 | 27 |

```{raw} latex
\endgroup
```

## From a guess

| $f$ | Guess | Newton | Halley | Secant | Steffensen | Newton, numerical |
|---|---|---|---|---|---|---|
| $x^2 - 2$ | 1 | 7 | 5 | 9 | 10 | 21 |

Steffensen's count, and which root it finds, depend on $f$'s scale: on $1000\,(x^2 - 2)$ from 1 it finds $-\sqrt 2$.
