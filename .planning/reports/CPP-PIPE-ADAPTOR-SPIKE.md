# Pipe adaptors for std::optional and std::expected: spike (2026-12-13)

A throwaway spike (`spike` agent, session scratchpad) tested the C++ design guide's pipe-adaptor rules (P1-P10 of
the principles-and-API brief; the decision in `CPP-DESIGN-LIBRARY-INVENTORY.md`, Section 4) on the five toolchains,
C++23 with the Numerixx test warning flags as errors. The header and its tests are kept beside the guide:
`C:\Users\kenne\.claude\skills\cpp-design\examples\pipe\` (`pipe.hpp`, `test.cpp`, `cases.cpp`, `cases.sh`).

## Design

One closure template `Closure<Verb, Payload>` holds the callable (or, for `ensure`, a predicate and an error) by
value. A verb is a tag type with a static `apply(carrier, payload)`. The closure's only `operator|` is a hidden
friend, a template over the carrier and the closure's own value category, constrained to an optional or expected
the verb accepts, and forwarding the payload with `std::forward_like`. Verbs: `and_then`, `transform`, `or_else`,
`transform_error` (each exactly the member), and the user verbs `ensure(pred, err)` and `tap(f)`. About 170 lines.

## Results

All checks pass on clang-cl, cl (19.52), gcc (16.1), clang (llvm-mingw 22, libc++) and emscripten (6.0.13):
- The pipe equals the member call in constant evaluation, for every verb, engaged and disengaged, and every carrier
  value category; a move-only value passes through an rvalue pipe.
- Of 32 combinations of carrier and callable value categories, the pipe compiles exactly when the member does.
- ADL finds the operator from another namespace without a using-declaration; an unrelated or a greedy
  unconstrained user `operator|` does not hijack it; a pipe with no verb is rejected.
- `noexcept` of the pipe equals that of the member; mixed chains of pipes and member calls work.

Diagnostics for misuse are shorter than the member call's (gcc 51 against 15 lines, but clang 16 against 39 and cl
12 against 81) and name the pipe rather than the standard library's internals; they stop at the closure's
`applicable` concept and do not name the verb's own requirement.

Cost: in release builds gcc, clang and clang-cl generate identical code for the pipe and member chains; cl leaves a
little dead code on the pipe form (about 24 per cent slower in a micro-benchmark of a five-step chain). In debug
builds a five-step chain costs 1.3 to 1.9 times the member chain (three extra calls per step). Emscripten's cost was
not measured.

## Refinements to the rules

1. The standard members are not SFINAE-friendly: a wrong callable is a hard error inside `<optional>` or
   `<expected>` in all three standard libraries. The pipe must therefore carry its own constraints for each verb
   (for `and_then`, a result of the same kind with the same error type), which duplicates the standard's
   requirements and can drift if the standard changes.
2. "`noexcept` as the member" is vacuous for the four standard verbs, which are never `noexcept`; it matters for
   the user's own verbs, and must also cover building the closure (the verb function and the closure's
   constructor): the test caught a missing clause on `ensure`.
3. The callable is stored by value: a non-copyable lvalue callable is rejected where the member would take it by
   reference, and a const lvalue callable loses its const. The rule should require callables that can be copied or
   moved into the closure.
4. A user's own, more specialised `operator|` on a specific carrier type beats the library's; nothing in the design
   prevents it, so it is a documented limit.
5. "The pipe compiles exactly when the member does" cannot be tested with a `requires`-expression, since the members
   hard-error; it needs compile-fail cases run by a small driver (`cases.cpp`, `cases.sh`).
6. The cost data support the rule that pipes exist for the user's own verbs (`ensure`, `tap`), not to re-spell the
   members, particularly where debug-build speed or cl matters.
