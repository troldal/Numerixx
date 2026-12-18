# Solve in other types

A `double` holds about 16 significant digits, which suits most problems. Sometimes you want `float`, to save memory or
time where 7 digits are enough, or a multiprecision type, when 16 digits are not. Every method works in any *real
type*, a type that behaves like a floating-point number ([Real types](../basics.md#real-types)).

## The type comes from the start

A solve runs in the type of its start: the ends of the *bracket* (an interval at whose ends `fn` has opposite signs), or
the guess. Write them in the type you want, and write `fn` to take that type (the examples write `rt` for
`nxx::roots`):

```{literalinclude} ../examples/roots_other_types.cpp
:start-after: // <float>
:end-before: // </float>
:dedent:
```

Write the literals in the type as well, `2.0f` and `2.0L`. A `float` `fn` on a `double` bracket compiles but is accurate
only to `float`: its root lies about $3 \times 10^{-8}$ from $\sqrt 2$ here, while `abs_error` still reports a
`double`'s bound. Each result is accurate to the precision of its type: about 7 digits for `float`; for `long double`,
whatever the platform gives it.

## Boost.Multiprecision

A Boost.Multiprecision type works the same way. Here is $\sqrt 2$ in `cpp_bin_float_50`, a binary type with 50 decimal
digits:

```{literalinclude} ../examples/roots_other_types.cpp
:start-after: // <multiprecision>
:end-before: // </multiprecision>
:dedent:
```

```{literalinclude} ../examples/roots_other_types.cpp
:language: text
:start-after: output = R"(
:end-before: )";
```

The root comes out to all 50 digits. `fn` returns `bin50(x * x - 2)`, the type itself rather than an expression
([Multiprecision types](../basics.md#multiprecision-types)); for the derivatives of Newton's and Halley's methods, see
[Give derivatives](derivatives.md#from-fn-itself).

Two things change in a multiprecision type:

- **Set `abs_tol` when a root may lie near zero.** The type's exponent range is enormous, so with the default
  tolerances the walk to a sign change near zero can seem never to end ([Set
  tolerances](tolerances.md#a-root-near-zero-set-abs_tol)).
- **The open methods try longer.** These step from a guess, and give up with `not_converged` after 4 times the type's
  bits in steps, 212 for a `double` ({cpp:struct}`nxx::roots::Newton`), so a failing solve takes longer to fail.

The program needs:

```{literalinclude} ../examples/roots_other_types.cpp
:start-after: // <includes>
:end-before: // </includes>
```
