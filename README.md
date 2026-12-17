<!-- GitHub shows one image per colour scheme; Doxygen, which reads this file as its main page, knows no <picture>. -->
<h1>
  <img alt="Numerixx" src="docs/sphinx/_static/numerixx-logo-light.svg#gh-light-mode-only" height="48">
  <img alt="Numerixx" src="docs/sphinx/_static/numerixx-logo-dark.svg#gh-dark-mode-only" height="48">
</h1>

A header-only C++23 library of numerical methods, in the spirit of GSL: small algorithms that combine, work with any
real type (including Boost.Multiprecision) and run in constant expressions. Numerixx itself throws nothing but
`std::bad_alloc` and catches nothing: failures are returned as `std::expected`, and an exception thrown by your callback
or your number type passes through unchanged.

Numerixx 2 is in development on the `dev` branch and currently provides numerical derivatives: central and one-sided
finite differences of orders up to 10, and Ridders' extrapolation with an error estimate, central or one-sided, for
the first to the fourth derivative; and roots of a function of one variable, in a bracket by bisection, Brent's method
or a safeguarded Newton or Halley, or from a guess by Newton, Halley or the secant method, each with a bound on its
error; and integrals of a function of one variable, by adaptive Gauss-Kronrod (the default), the tanh-sinh rule (also
on infinite intervals) or Romberg's method, each with an error estimate, or by a fixed Gauss-Legendre rule.

Numerixx 1.x is at the tag `v1.1.0-legacy`. Numerixx 1.x and Numerixx 2 must not be used in one program: both define
`nxx::deriv`, and the linker would merge templates of the same name without a diagnostic.

```cpp
#include <numerixx/deriv.hpp>
#include <cmath>

auto d = nxx::deriv::derivative([](double x) { return std::sin(x); }, 1.0); // central difference
if (d) { double const slope = *d; /* cos(1) to about 1e-10 */ }

using nxx::deriv::Central, nxx::deriv::Forward, nxx::deriv::Ridders;
auto d4 = nxx::deriv::derivative<Central<4>>([](double x) { return std::sin(x); }, 1.0); // about 1e-13
auto df = nxx::deriv::derivative<Forward<2>>([](double x) { return std::sqrt(x); }, 0.5); // never evaluates below x
auto dr = nxx::deriv::derivative<Ridders>([](double x) { return std::sin(x); }, 1.0);     // adapts its step
if (dr) { /* dr->value is cos(1) to about 1e-14, *dr->abs_error estimates its error */ }
auto d2 = nxx::deriv::derivative<Ridders, 2>([](double x) { return std::sin(x); }, 1.0);  // f'', about 1e-12
auto de = nxx::deriv::derivative<nxx::deriv::ForwardRidders>([](double x) { return std::sqrt(x); }, 0.0625);
// x and above only, with an error estimate: for a domain edge, or the end of a correlation's range
auto d3 = nxx::deriv::derivative<Central<2>, nxx::deriv::order::third>([](double x) { return std::sin(x); }, 1.0);

static_assert(*nxx::deriv::derivative([](double x) { return x * x; }, 3.0, {.step = 0.5}) == 6.0);
```

```cpp
#include <numerixx/roots.hpp>

namespace rt = nxx::roots;
auto r = rt::solve<rt::Brent>([](double x) { return x * x - 2.0; }, rt::Bracket{1.0, 2.0});
if (r) { /* r->value is sqrt(2) to about 1e-16; r->abs_error bounds its distance to fn's sign change */ }

auto fdf = [](double x) { return std::pair{x * x - 2.0, 2.0 * x}; }; // f and f'
auto n = rt::solve<rt::Newton>(fdf, 1.0); // from a guess, finishing inside the first sign change it crosses

auto f = [](double x) { return x * x - 2.0; };
auto m = rt::solve<rt::Newton>(f, nxx::deriv::derivative_of(f), 1.0); // f' numerically (#include <numerixx/deriv.hpp>)

auto s = rt::search(f, 1.0).and_then([&](rt::Bracket<double> b) { return rt::solve<rt::Brent>(f, b); }); // no bracket
```

```cpp
#include <numerixx/quadrature.hpp>

auto q = nxx::quadrature::integrate([](double x) { return std::exp(x); }, 0.0, 1.0); // adaptive G7-K15, 150 evaluations
if (q) { /* q->value is e - 1 to a few eps (2.2e-16); q->abs_error, 1.9e-14, estimates its error */ }
```

The default tolerances give the full precision of the type at every magnitude: a root at 1e-12 keeps its digits, with
no tolerance to set. A sign change near 0 that fn does not evaluate to exactly 0 is approached down to the type's
smallest numbers, so set `abs_tol` there (`{.abs_tol = 1e-12}`). `abs_error` bounds the distance to a sign change of
fn as evaluated; how far that is from the exact root depends on fn's own rounding.

## Using it

With [CPM](https://github.com/cpm-cmake/CPM.cmake):

```cmake
CPMAddPackage("gh:troldal/Numerixx#dev")
target_link_libraries(app PRIVATE numerixx::numerixx)
```

The API documentation is generated with Doxygen: build the target `numerixx_docs`, or run `doxygen docs/Doxyfile` in
the project root.

## Logo

The logo, its mark alone and the favicon are in `docs/sphinx/_static/` (`numerixx-logo-{light,dark}.svg`,
`numerixx-mark-{light,dark}.svg`, `favicon.svg`, and `numerixx-logo.pdf` for print), drawn from outlines of IBM Plex
Mono (SIL Open Font License) by `uv run docs/sphinx/make_logo.py`. Where only text will do:

```text
 _ __  __  ____  __ _  _
| '_ \ \ \/ /\ \/ /|_||_|
| | | | >  <  >  <  _  _
|_| |_|/_/\_\/_/\_\|_||_|

numerixx -- header-only numerical algorithms for C++23
```

## License

MIT, except third-party data: the Shomate coefficients of nitrogen in `docs/deriv-book/code/shomate.hpp`
are NIST Standard Reference Data (NIST Chemistry WebBook, SRD 69), (c) U.S. Secretary of Commerce, reproduced with
attribution and not covered by the MIT licence.
