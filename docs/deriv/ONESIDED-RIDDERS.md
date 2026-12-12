# One-sided Ridders: prototype study (step 1)

Status: the study behind `nxx::deriv`'s Phase 5 (`PHASE5_API.md`), which adopted its result; kept as its evidence.
The prototype in `.scratch/onesided/` was never committed.

Library at 56d27a1. Prototype and harness in `.scratch/onesided/` (ignored): `proto.hpp` is a copy of
`detail::ridders` with the base as a parameter; with the central base it reproduces the library bit for bit (value,
estimate and evaluation count identical in 21,600 cases, double and float, N = 1 to 4). Built with GCC 16, `-O2`;
references are closed forms in long double.

## What was tested

- **Base:** `Forward<1>` for order N, nodes 0 .. N, fn(x) evaluated once and reused. The library's level conventions
  carry over: actual distance for N = 1, actual offsets (the divided difference) for N = 2, nominal step plus the
  node-rounding term for N = 3, 4. Column j divides by 2^j - 1. Divided differences on the actual nodes for N = 3, 4
  were also tried: 1.5 to 2 times more accurate in double, worse coverage in float; not pursued.
- **Everything else as in the library:** stall of two levels, the untrusted test (4 and 64), restarts below a
  non-finite level, 32 levels, exact-agreement stop, the diagonal check.
- **Random study:** the nine functions of Phases 3 and 4, 300 points each in [0.2, 3], plus 400 poles 1/(t - a) at
  x = 0 ahead (a in (1/128, 1/32), inside the initial span) and 400 behind (never sampled by a forward base).
  "Covered": actual error <= estimate. "Gross": error > 1e-4 (double) or 1e-1 (float) relative to max(|f^(N)|, 1).
- **Edge cases:** sqrt and log at 1e-2 to 1e-8, exp and log that are NaN below x (x exactly at the edge), poles at
  distance 1e-1 to 1e-4 behind x, and poles ahead.
- **Not tested:** multiprecision types; Backward (the mirror: negation is exact, so `Backward` on f at x equals
  (-1)^N `Forward` on f(-t) at -x bit for bit; to be confirmed by the step-2 tests).

## Three changes were needed

Carried over unchanged, the one-sided base is weaker than central, for reasons that each have a targeted fix:

1. **The rounding floor must follow the tableau.** The library's floor for the best entry is the floor of the newest
   level. With 4^j - 1 divisors the tableau amplifies that rounding by about 1.4; with 2^j - 1 by about 3.5, so the
   estimate is too small. The fix carries the floor through the same recurrence with absolute values:
   floor(i, j) = (2^j floor(i, j-1) + floor(i-1, j-1)) / (2^j - 1).

   | double, N = 1, s/32 | Covered | Worst actual / estimate | Poles uncovered (ahead / behind) |
   |---|---|---|---|
   | library floor | 97.5% | 8.9 | 7 / 4 |
   | propagated floor | 99.4% | 2.6 | 0 / 0 |

   float N = 2: the worst case drops from 12.9 to 4.0 times the estimate.
2. **An untrusted restart should start below the last step tried, not at half the previous initial step.** Near a
   domain edge the central base sees NaN beyond the edge and restarts at the failing step; a forward base never sees
   the edge, so it only gets untrusted results, and halving the initial step once per tableau runs out of levels
   long before the step reaches the scale of x. Fast descent leaves the double random study unchanged (identical
   numbers for N = 1 to 3, a lower maximum cost for N = 4) and fixes every edge case below.
3. **Initial step max(|x|, 1) / 32 for every N.** The rules reach N h, not h or 2h. Larger starts give gross errors
   on the faster functions, which the estimate reports but which a smaller start avoids (sweep below).

A small fourth rule is optional: when the levels run out, return the untrusted result with the smallest estimate,
not the last one. With fast descent the last is the noisiest. It matters only for float N = 2, where it reduces the
gross cases from 12 to 5 and the worst error from 8e6 to 2e3 times |f''|, both still flagged by their estimates.

## Random study, proposed configuration

The one-sided method uses the propagated floor, fast descent and s/32, with the library's fallback (the last
untrusted result): the configuration that ships (`docs/PHASE5_API.md`). It is identical to the best-fallback variant
except for float N = 2's gross count. "Stencil" is the most
accurate `Forward<P>` at its default step (no estimate).

| type | N | Method | Covered | Worst act./est. | Median rel. error | 90% rel. error | Evaluations, median / max | Poles uncovered (ahead / behind) | Gross |
|---|---|---|---|---|---|---|---|---|---|
| double | 1 | central Ridders | 99.0% | 3.4 | 1.0e-14 | 5.4e-14 | 14 / 22 | 0 / 0 | 0 |
| double | 1 | one-sided Ridders | 99.4% | 2.6 | 1.6e-13 | 6.7e-13 | 10 / 13 | 0 / 0 | 0 |
| double | 1 | `Forward<4>` | - | - | 4.1e-12 | 1.6e-10 | 5 | - | 0 |
| double | 2 | central Ridders | 99.6% | 3.4 | 4.2e-13 | 4.8e-12 | 17 / 23 | 0 / 0 | 0 |
| double | 2 | one-sided Ridders | 99.8% | 2.0 | 1.1e-10 | 8.9e-10 | 17 / 23 | 0 / 0 | 0 |
| double | 2 | `Forward<4>` | - | - | 3.3e-9 | 1.1e-7 | 6 | - | 0 |
| double | 3 | central Ridders | 100% | 1.1 | 2.9e-11 | 4.3e-10 | 32 / 40 | 0 / 0 | 0 |
| double | 3 | one-sided Ridders | 99.9% | 2.0 | 3.9e-8 | 2.5e-7 | 22 / 28 | 0 / 0 | 0 |
| double | 3 | `Forward<4>` | - | - | 4.8e-7 | 9.2e-6 | 7 | - | 27 |
| double | 4 | central Ridders | 99.9% | 2.4 | 7.2e-10 | 1.5e-8 | 29 / 37 | 0 / 0 | 1 |
| double | 4 | one-sided Ridders | 99.8% | 1.8 | 2.1e-6 | 1.7e-5 | 29 / 37 | 2 / 0 | 5 |
| double | 4 | `Forward<4>` | - | - | 2.6e-5 | 3.1e-4 | 8 | - | 473 |
| float | 1 | central Ridders | 98.2% | 3.4 | 1.7e-6 | 8.8e-6 | 10 / 18 | 0 / 0 | 0 |
| float | 1 | one-sided Ridders | 99.2% | 4.4 | 9.5e-6 | 3.8e-5 | 7 / 10 | 0 / 0 | 0 |
| float | 2 | central Ridders | 99.7% | 1.7 | 1.1e-5 | 7.3e-5 | 13 / 17 | 0 / 0 | 0 |
| float | 2 | one-sided Ridders | 99.7% | 4.0 | 7.9e-4 | 4.1e-3 | 11 / 41 | 0 / 0 | 12 |
| float | 3 | central Ridders | 100% | 0.97 | 1.3e-4 | 9.0e-4 | 24 / 28 | 0 / 0 | 0 |
| float | 3 | one-sided Ridders | 99.4% | 27 | 2.3e-2 | 1.6e-1 | 13 / 28 | 0 / 0 | 115 |
| float | 4 | both | - | - | 1e-3 and 1.8 | - | - | - | - |

Only float N = 3 one-sided has a case beyond 6 times the estimate (worst 27, under 0.05% of its cases). The
one-sided estimate is more conservative for N = 1 and 2: a median of 14 and 21 times the actual error in double,
against 7 and 16. For N = 3 and 4 both methods are at about 65 and 250 times.

**Accuracy:** the one-sided method is 16, 260, 1300 and 3000 times less accurate than central for N = 1 to 4. Still,
it is 24, 18, 11 and 12 times more accurate than the best `Forward<P>` by median (`Forward<6>` for N = 1 to 3,
`Forward<4>` for N = 4), and it gives an estimate. The table shows `Forward<4>`.

## Initial step sweep (double, propagated floor)

| N | Divisor | Covered | Worst act./est. | Median rel. error | Evaluations, median / max | Gross |
|---|---|---|---|---|---|---|
| 1 | 4 / 16 / **32** / 64 | 99.0 / 99.1 / **99.4** / 99.5% | 3.5 / 3.6 / **2.6** / 2.1 | 6.8e-14 / 1.1e-13 / **1.6e-13** / 2.2e-13 | 11/16, 10/13, **10/13**, 9/12 | 1 / 0 / **0** / 0 |
| 2 | 4 / 16 / **32** / 64 | 99.6 / 99.7 / **99.8** / 99.8% | 1.6 / 2.0 / **2.0** / 1.5 | 3.2e-11 / 6.7e-11 / **1.1e-10** / 2.0e-10 | 21/41, 19/23, **17/23**, 17/21 | 5 / 1 / **0** / 0 |
| 3 | 4 / 16 / **32** / 64 | 99.7 / 99.9 / **99.9** / 99.9% | 2.0 / 2.0 / **2.0** / 1.5 | 1.0e-8 / 2.3e-8 / **3.9e-8** / 8.1e-8 | 31/73, 25/40, **22/28**, 22/25 | 5 / 1 / **0** / 0 |
| 4 | 4 / 16 / **32** / 64 | 99.3 / 99.8 / **99.8** / 99.9% | 12 / 12 / **1.8** / 1.0 | 5.8e-7 / 9.1e-7 / **2.1e-6** / 4.8e-6 | 37/93, 29/49, **29/45**, 25/113 | 18 / 9 / **5** / 34 |

s/32 is the smallest step with no gross errors for N = 1 to 3. For N = 4 it has the fewest gross errors, and its
worst case is 1.8 times the estimate where s/16 reaches 12. Float prefers larger steps (s/8 for N = 2 and 3), but
the double criterion is the one that matters.

## Edge cases (double)

Each cell gives the relative error, then the evaluations. NC means the error is above the estimate.

| N | Case | Central Ridders | One-sided, library restarts | One-sided, proposed | `Forward<4>` |
|---|---|---|---|---|---|
| 1 | sqrt at 1e-6 | 1.5e-14, 50 | 0.79 NC, 33 | 4.8e-13, 28 | 0.89 |
| 1 | log at 1e-8 | 2.0e-13, 64 | 1.0 NC, 33 | 1.8e-12, 33 | 1.0 |
| 1 | exp, NaN below x = 1 | non_finite, 64 | 7.1e-14, 9 | 7.1e-14, 9 | 6.8e-13 |
| 1 | pole 1e-4 behind | 6.1e-2, 64 | 9.9e-6, 33 | 8.4e-14, 22 | 0.76 |
| 2 | sqrt at 1e-6 | 3.2e-12, 55 | 1.0 NC, 65 | 1.1e-9, 55 | 1.0 |
| 2 | exp, NaN below x = 1 | non_finite, 65 | 1.1e-11, 15 | 1.1e-11, 15 | 1.1e-10 |
| 2 | pole 1e-4 behind | 1.0 NC, 65 | 0.79 NC, 65 | 4.6e-11, 43 | 1.0 |
| 3 | sqrt at 1e-6 | 3.6e-10, 55 | 1.0 NC, 97 | 4.0e-9, 79 | 1.0 |
| 3 | exp, NaN below x = 1 | non_finite, 32 | 1.4e-7, 22 | 1.4e-7, 22 | 1.9e-8 |
| 3 | pole 1e-3 behind | 11 NC, 128 | 4.7e-8, 97 | 2.9e-8, 52 | 1.0 |
| 4 | log at 1e-8 | 1.9e-7, 51 | 1.0 NC, 129 | 2.9e-6, 129 | 1.0 |
| 4 | exp, NaN below x = 1 | non_finite, 33 | 4.7e-7, 25 | 4.7e-7, 25 | 2.0e-6 |
| 4 | pole 1e-4 behind | 1.0 NC, 129 | 0.99 NC, 129 | 8.4e-7, 81 | 1.0 |

The proposed configuration covers every edge case, in double and float (64 and 32 cases; full table in
`.scratch/onesided/edge_out.txt`). With the default step, x = 1e-8 for N = 4 uses all 32 levels. A step on fn's own
scale, h = x / 8, takes 33 evaluations there, with an error of 6.6e-6.

## Recommendation: ship, as a documented weaker method for one side

Ship, with the propagated floor, fast descent on untrusted restarts and s/32 for every N; the best-fallback rule is
optional. In double, coverage equals central's: 99.4 to 99.9% against 99.0 to 100%, with the worst case at most 2.6
times the estimate against 3.4. Accuracy is lower by the factors above. Document the method as the method for a fn
that is undefined or different beyond x:
- x at a domain edge or within about 2^-31 of it, where central fails with non_finite;
- piecewise functions, or the end of a correlation's range;
- a one-sided derivative at a kink.

Where both sides are available, central Ridders is the better choice, also near NaN edges, because it uses the NaN
to find the scale.

Caveats to document:
- **float:** N = 1 is good to about 1e-5 and N = 2 to about 1e-3. N = 3 has a worst case of 27 times the estimate,
  and N = 4 is noise. Should the precision warning also cover N = 3 for this method?
- **Poles ahead inside the initial span:** 2 of 400 are uncovered for N = 4, by up to 4.9 times. Central has none.
- **Cost:** at most 33, 65, 97 and 129 evaluations for N = 1 to 4, since fn(x) is shared.

## An issue in the existing library, found on the way

Central Ridders fails on poles close to x, where fn is finite on both sides. With 1/(t - a) at 0 and |a| = 1e-3 or
1e-4:
- f''' and f'''' are 11 times or 100% off with an estimate that does not cover the error, after all 128 or 129
  evaluations;
- f'' at 1e-4 has the same problem;
- f' at 1e-4 is 6% off, with a large estimate.

The documented limit ("the nearest bad point at least about 2^-34 max(|x|, 1) away") holds for non-finite points
only. The cause is the same slow descent. With fast descent the central method gets 1.5e-15 to 3.8e-9 covered in 32
to 88 evaluations. Its random study is unchanged for double N = 1 to 4 and float N = 1 to 3; float N = 4 has more
gross cases (214 against 88, noise either way). This changes `include/`, so it is a separate decision. Carrying the
floor through the tableau would also tighten central slightly, from 99.0% to 99.3% covered for double N = 1.
