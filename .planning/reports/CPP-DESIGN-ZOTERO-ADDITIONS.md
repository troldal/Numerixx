# Sources to add to Zotero for the C++ design guide

The one list of works the C++ design guide's research recommends adding to the Zotero library. Each brief's
"Gaps and acquisitions" is merged here; the inventory's Section 5 (`CPP-DESIGN-LIBRARY-INVENTORY.md`) lists the
gaps by topic. When a work is added, mark it "added" with the date and its item key; the next brief then reads it as
library evidence rather than from the web.

Each entry: priority, the work, its identifier, whether it is open access, what it adds, and its status.
- Priority: high (closes a gap a rule rests on), medium (deepens a rule), low (useful background).
- "Verified": the identifier was checked by `zotero-researcher` against Crossref, Open Library or the publisher.
  "To verify": not checked yet.

## From the errors-and-contracts brief (2026-12-13)

- **high.** Berne et al. 2025, P2900R14 "Contracts for C++" (WG21).
  - https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2025/p2900r14.pdf; open access.
  - Adds: the adopted C++26 contracts (semantics, the violation handler, constant evaluation). Read on the web.
- **high.** Abrahams 2000, "Exception-Safety in Generic Components", in Generic Programming (LNCS, Springer).
  - DOI 10.1007/3-540-39953-4_6, verified; not open access (an archived copy from boost.org exists).
  - Adds: the basic, strong and nothrow guarantees and exception neutrality at their source. Read on the web.
- **medium.** Sutter 2019, P0709R4 "Zero-overhead deterministic exceptions" (WG21).
  - https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2019/p0709r4.pdf; open access.
  - Adds: the taxonomy of failures; preconditions as bugs. Read on the web.
- **medium.** Sutter 2000, Exceptional C++ (Addison-Wesley).
  - ISBN 0201615622, verified.
  - Adds: Items 8-19 on exception safety, which C++ Coding Standards Items 71-72 condense. Not read.
- **medium.** Sutter 2002, More Exceptional C++ (Addison-Wesley).
  - ISBN 020170434X, verified.
  - Adds: Items 17-23 on exception safety. Not read.
- **low.** Sutter 2005, Exceptional C++ Style (Addison-Wesley).
  - ISBN 0201760428, verified.
  - Adds: Items 11-16. Not read.
- **low.** Dusikova 2024, P3068R6 "Allowing exception throwing in constant-evaluation" (WG21).
  - https://open-std.org/JTC1/SC22/WG21/docs/papers/2024/p3068r6.html; open access.
  - Adds: `throw` in constant evaluation (C++26). Read on the web.
- **low.** Wlaschin 2018, Domain Modeling Made Functional (Pragmatic Bookshelf).
  - ISBN 9781680502541, verified.
  - Adds: the classification of failures behind railway-oriented programming. Not read.

## From the values-and-types brief (2026-12-13)

- **high.** Parent 2013, "Value Semantics and Concept-based Polymorphism" (slides; "Inheritance Is the Base Class
  of Evil" is its short version, video only).
  - Open PDF on sean-parent.stlab.cc; no DOI.
  - Adds: the origin of value-based polymorphism and regular types in practice. Read on the web.
- **high.** Parent 2015, "Better Code: Data Structures" (slides).
  - Open PDF on sean-parent.stlab.cc; no DOI.
  - Adds: "no incidental data structures". Read on the web.
- **medium.** Dehnert and Stepanov 2000, "Fundamentals of Generic Programming", in Generic Programming (LNCS).
  - DOI 10.1007/3-540-39953-4_1, verified; closed, but the 1998 preprint is open:
    https://stepanovpapers.com/DeSt98.pdf.
  - Adds: the formal definition of regular types. Preprint read.
- **medium.** Parent 2014, "Goal: Implement Complete & Efficient Types" (slides).
  - Open; no DOI.
  - Adds: complete types, the moved-from state. Read on the web.
- **medium.** Parent, P2345R0 (WG21), on relaxing what a moved-from object must support.
  - open-std.org; open access.
  - Adds: the "partially formed" moved-from state. Read on the web.
- **medium.** The Boost.Multiprecision documentation, Introduction (expression templates, passing values).
  - boost.org; open.
  - Adds: why generic code must not use `auto` on arithmetic with multiprecision types. Read on the web.
- **low.** Parent 2013, "C++ Seasoning" (slides).
  - Open; no DOI.
  - Adds: no raw loops (nothing on values). Read on the web.
- **low.** Romer, P2027R0 (WG21), the paper P2345R0 answers.
  - open-std.org; open access. Not read.

## From the polymorphism-and-patterns brief (2026-12-13)

All open access and read on the web unless noted.
- **high.** Parent 2017, "Better Code: Runtime Polymorphism" (talk; slides).
  - Adds: value-based runtime polymorphism, the type-erasure design.
- **high.** P0792R14, `function_ref` (WG21, C++26).
  - Adds: the non-owning callable wrapper; the trade-offs behind decision 2.
- **high.** P0288R9, `move_only_function` (WG21, C++23).
  - Adds: the owning callable wrapper to store instead of `std::function`.
- **high.** P2855R1, member customisation points (WG21).
  - Adds: why `std::execution` replaced `tag_invoke` with named members and concept opt-ins, the mechanism Numerixx's
    method protocols use.
- **medium.** P0847R7, deducing `this` (WG21, C++23).
  - Adds: the replacement for CRTP as a mixin.
- **medium.** P2279R0, the case for a language feature for customisation points (WG21).
  - Adds: the survey of ADL, CPOs and `tag_invoke`.
- **medium.** Sutter 2001, "Virtuality", C/C++ Users Journal 19(9).
  - Adds: the non-virtual interface idiom at its source.
- **medium.** Stroustrup, A Tour of C++, 3rd ed. (Addison-Wesley, 2022).
  - ISBN 978-0-13-681648-5, verified; not open. The library has only the 2014 edition.
  - Adds: concepts and current C++ from the language's author. Not read.
- **low.** P0608R3, the `variant` converting-constructor fix (WG21, C++20).
- **low.** P1895R0, `tag_invoke` (WG21).
- **low.** Henney 2000, "Valued Conversions". No identifier found.
- Context only, never as dependencies: Boost.TypeErasure (BSL-1.0), Dyno (BSL-1.0, experimental), microsoft/proxy
  (MIT, archived 2026-01-29).

Correction for the library: the Liskov item (GPKJSG32) lacks date, venue and DOI; its DOI is 10.1145/62139.62141
(verified, Crossref).

## From the generic-and-compile-time brief (2026-12-13)

All WG21 papers are open access on open-std.org, no DOI, and were read on the web.
- **high.** Bangerth 2025, "Experience converting a large mathematical software package written in C++ to C++20
  modules".
  - arXiv 2506.21654, verified (v2 2026); open access.
  - Adds: the one measured conversion of a numerical library to modules. Abstract read; the full text is a priority.
- **high.** P1938R3, `if consteval` (Revzin, Smith, Sutton, Vandevoorde 2021).
  - Adds: why `if consteval` replaces `std::is_constant_evaluated()`.
- **high.** P2448R2, "Relaxing some constexpr restrictions" (Revzin 2022).
  - Adds: a constexpr function that can never be constant-evaluated is no longer ill-formed (C++23).
- **high.** P1383R2, "More constexpr for <cmath> and <complex>" (Rosten 2023).
  - Adds: constexpr `sqrt`, `exp` and friends in C++26; compile-time and run-time results may differ.
- **high.** P0533R9, "constexpr for <cmath> and <cstdlib>" (Rosten and Rosten 2021).
  - Adds: what C++23 made constexpr; GCC's rejection of overflow in constant evaluation.
- **medium.** P2647R1, "Permitting static constexpr variables in constexpr functions" (Revzin and Wakely 2022).
- **medium.** P2242R3, "Non-literal variables (and labels and gotos) in constexpr functions" (Voutilainen 2021).
- **medium.** P2593R1, "Allowing static_assert(false)" (Revzin 2022).
- **low.** The Boost.Math documentation on real-type requirements, archetypes and constants, and the
  Boost.Multiprecision page on constexpr support (boost.org; open; read).
- **low.** Xu 2025, "C++20 Modules: Best Practices from a User's Perspective" (blog; open; read).

## From the inventory's gaps (2026-12-12), not yet checked by a brief

- **high.** Sean Parent's "Better Code" talks on algorithms and concurrency, slides or transcripts. To verify.
  Topics: algorithms, tasks. (His values and runtime-polymorphism talks are above.)
- **medium.** Wlaschin, "Railway Oriented Programming" (talk and article). Read on the web by the errors brief.
- **medium.** Ousterhout, A Philosophy of Software Design. To verify. Topic: simplicity, deep modules.
- **medium.** Parnas 1972, "On the criteria to be used in decomposing systems into modules". To verify. Topic:
  information hiding.
- **medium.** Winters, Manshreck and Wright 2020, Software Engineering at Google. To verify. Topic: API
  evolution, Hyrum's law.
- **low.** The Boost library requirements and guidelines; Abseil "Tip of the Week". Web. Topic: header-only
  design, naming.
- **medium.** Austern 1999, Generic Programming and the STL (Addison-Wesley). ISBN 0201309564, verified by the
  generic-and-compile-time brief; not open. Topic: the STL's concept taxonomy. Not read.
- **low.** The C++ Core Guidelines, a dated snapshot. Web. Topic: all.
- **low.** Bancila, Modern C++ Programming Cookbook; Andrist and Sehr, C++ High Performance. To verify. Topic:
  recent practice.
- Lakos, Large-Scale C++ Vol. II: not published (contracts against input validation, physical design).
