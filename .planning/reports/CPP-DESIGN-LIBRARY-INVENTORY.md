# C++ software design in the Zotero library: an inventory

Date: 2026-12-12. Requested as groundwork for a distilled, cited C++ design guide, used to design and review APIs;
first use is a header-only C++23 numerical library. Profile software, depth standard, library only.

## Assumptions

1. Scope: books and papers on C++ design, architecture and practice, plus the general design books a C++ guide would
   cite (SOLID, design by contract, testing, patterns). Left out: beginners' C++ textbooks (Horton, Deitel, Mueller),
   CMake books, domain-driven design, web and enterprise architecture. They are listed by key only where they turned
   up.
2. Pages are printed pages. Where the PDF has page labels that match the printed numbers, the labels were used; where
   it has none, the offset was set with `page_map.py` on sample pages and is given below. "pdf N" marks a PDF page
   whose printed number was not established.
3. "Standard" is the latest C++ standard the book treats, judged from its title, preface and contents.
4. "ZotSeek" records whether ZotSeek's semantic search surfaced the item. It surfaced papers but none of the books, in
   every query tried; whether the books are indexed at all was not established. All items listed have a PDF
   attached in Zotero; full text was read from the PDF with PyMuPDF, not from ZotSeek.
5. The topic map works at chapter, item and section level from the books' contents pages and outlines. Passages were
   read for the claims in "Disagreements" and for any statement of what a book recommends; those are marked (read).
   A topic listed for a book without (read) means its contents put the topic there, not that its advice was checked.
6. Year is Zotero's date. Where that is a reprint or digital collection, the original year is given too.
7. No BibTeX was exported: the guide will cite a subset, and that is when to export. The keys are here.
8. Kenneth's conventions (the global CLAUDE.md, "C++ conventions") are the yardstick in the topic map; "fit" says
   whether a source supports, qualifies or contradicts a convention.

## How the library was searched

- Zotero metadata search by title and author for every well-known C++ design author and title (Meyers, Sutter,
  Alexandrescu, Stroustrup, Stepanov, Lakos, Iglberger, Parent, Josuttis, Vandevoorde, Grimm, Gregory, Turner,
  Reddy, Pikus, Cukic, Martin, Feathers, Beck, Gamma, Liskov, Meyer, Parnas, Abrahams and others), and by tag
  (`C++`, `Programming fundamentals`, `Software development practices`, `Software architecture`).
- Zotero's full-text index (`search_fulltext.py`) for phrases such as "header-only", "type erasure", "value
  semantics", "std::expected", "regular type".
- ZotSeek semantic search for the topics a-l.
- The outlines (bookmarks) of 48 book PDFs, dumped with PyMuPDF and checked against printed page numbers; contents
  pages where a PDF has no outline.
- `find_in_pdf.py` and page extraction for the passages cited in the disagreements.

Page offsets for PDFs without matching labels (printed = pdf - offset): Iglberger 20; Beautiful C++ 25; Effective
Modern C++ 18; Effective C++ 3rd 21; TC++PL 4th 15; Reddy 2nd 24 (its labels run one ahead of the printed numbers);
Clean Code 31; Tulach 30; Mak MEAP v4 6; Toth 6. Roth's Clean C++ has no labels and a drifting offset (12 to 10), so it
is cited by pdf page.

## 1. The items

ZS = surfaced by ZotSeek. All have a PDF. Std = latest C++ standard treated (pre = pre-standard; - = language
neutral or not C++).

### Core C++ design books

| Key | Authors | Title (short) | Ed. | Year | Std | ZS |
|---|---|---|---|---|---|---|
| 47ZM2268 | Iglberger | C++ Software Design | 1 | 2022 | 20 | no |
| EAYT2EKJ | Davidson, Gregory | Beautiful C++: 30 Core Guidelines | 1 | 2022 | 20 | no |
| JWVXD5TM | Grimm | C++ Core Guidelines Explained | 1 | 2022 | 20 | no |
| 2QFA2WW7 | Meyers | Effective C++ | 3 | 2008 (first 2005) | 98/TR1 | no |
| H5KWXI9G | Meyers | Effective C++ Digital Collection (EC++3, MEC++, ESTL) | - | 2012 (1996-2005) | 98 | no |
| 5I6XNR8A | Meyers | Effective Modern C++ | 1 | 2014 | 14 | no |
| RFQVWBNQ | Sutter, Alexandrescu | C++ Coding Standards | 1 | 2005 | 03 | no |
| UZJS4DY4 | Lakos, Romeo, Khlebnikov, Meredith | Embracing Modern C++ Safely | 1 | 2022 | 11/14 | no |
| L9HH7BUX | Turner | C++ Best Practices | 2 | 2022 | 20 | no |
| KNMGFM6Q | Roth | Clean C++ | 1 | 2017 | 17 | no |
| 5SJ3WVIB | Reddy | API Design for C++ | 2 | 2024 | 23 | no |
| 4MBXLCIM | Reddy | API Design for C++ | 1 | 2011 | 03/0x | no |
| THEZ5SYQ | Lakos | Large-Scale C++ Vol. I: Process and Architecture | 1 | 2020 | - | no |
| PJDQ8CYQ | Lakos | Large-Scale C++ Software Design | 1 | 1996 | pre | no |

### Patterns, generic and functional programming

| Key | Authors | Title (short) | Ed. | Year | Std | ZS |
|---|---|---|---|---|---|---|
| 8U6RYP27 | Gamma, Helm, Johnson, Vlissides | Design Patterns | 1 | 1995 | pre | no |
| BZYMMZ22 | Pikus | Hands-On Design Patterns with C++ | 1 | 2019 | 17 | no |
| 7U8MK2BC | Nesteruk | Design Patterns in Modern C++ (Apress) | 1 | 2018 | 17 | no |
| YT6CCAZY | Nesteruk | Design Patterns in Modern C++ (Leanpub) | - | 2018 | 17 | no |
| YCXI2FXY | Alexandrescu | Modern C++ Design | 1 | 2001 | 98 | no |
| GDH49ERA | Vandevoorde, Josuttis, Gregor | C++ Templates | 2 | 2018 | 17 | no |
| PH7V6DV5 | Abrahams, Gurtovoy | C++ Template Metaprogramming | 1 | 2005 | 03 | no |
| GHI66CNC | Stepanov, McJones | Elements of Programming (authors' ed.) | - | 2019 (2009) | subset | no |
| P54ZWI62 | Stepanov, Rose | From Mathematics to Generic Programming | 1 | 2015 | 11 | no |
| 37U6CFXG | Cukic | Functional Programming in C++ | 1 | 2019 | 17 | no |
| DAZYSU8I | Dargo | C++ Concepts | 1 | 2022 | 20 | no |
| D2MHNBD9 | Barton, Nackman | Scientific and Engineering C++ | 1 | 1994 | pre | no |
| HWLFIWQ7 | Toth | A Complete Guide to Standard C++ Algorithms | 1 | 2023 | 20 | no |

### Language references and standard-by-standard guides

| Key | Authors | Title (short) | Ed. | Year | Std | ZS |
|---|---|---|---|---|---|---|
| 9DFSV5PF | Stroustrup | A Tour of C++ | 1 | 2014 | 11 | no |
| P57B5PQQ | Stroustrup | The C++ Programming Language | 4 | 2013 | 11 | no |
| 56UMYWGK | Stroustrup | The C++ Programming Language | 3 | 1997 | 98 | no |
| CN3VFCBD | Stroustrup | Programming: Principles and Practice Using C++ | 1 | 2009 | 03 | no |
| LR2EMPTA | Josuttis | C++17 - The Complete Guide | 1 | 2019 | 17 | no |
| IIIWMAWP | Josuttis | C++20 - The Complete Guide | 1 | 2022 | 20 | no |
| 57JDMP87 | Josuttis | C++23 - The Complete Guide | 1 | 2026 | 23 | no |
| WCHTSH5D | Josuttis | C++ Move Semantics - The Complete Guide | 1 | 2020 | 20 | no |
| 69CH5N78 | Josuttis | The C++ Standard Library | 2 | 2012 | 11 | no |
| 7NXBP4VL | Fertig | Programming with C++20 | 2 | 2024 | 20 | no |
| VN6CS8P8 | Gregoire | Professional C++ | 6 | 2024 | 23 | no |
| XY45RKWA | Gregoire | Professional C++ | 5 | 2021 | 20 | no |
| KJ2VJ8C6 | Williams | C++ Concurrency in Action | 2 | 2019 | 17 | no |
| JVLRFP6D | Guntheroth | Optimized C++ | 1 | 2016 | 14 | no |
| MEL5EGTX | Pikus | The Art of Writing Efficient Programs | 1 | 2021 | 17 | no |
| F8NW9NBF | Lospinoso | C++ Crash Course | 1 | 2019 | 17 | no |
| JSVEFAFW | Mak | Object-Oriented Software Design in C++ | MEAP v4 | 2024 | - | no |
| IBIUQ83G | Mak | Object-Oriented Software Design in C++ | MEAP v1 | 2023 | - | no |
| 2W48IKAZ | Stevanovic | Advanced C and C++ Compiling | 1 | 2014 | - | no |

Older Gregoire editions (WXRHEKV8, EF75PV7U, DUAD7TZM, SHSEQZA2) and D9RQKLNH (Di Gennaro, Advanced C++
Metaprogramming) are in the library but were not mapped.

### General design, testing and contracts (language neutral or other languages)

| Key | Authors | Title (short) | Ed. | Year | Lang. | ZS |
|---|---|---|---|---|---|---|
| 96RWN7EC | Martin | Clean Code | 1 | 2009 | Java | no |
| CYE9YFB5 | Martin | Clean Architecture | 1 | 2018 | - | no |
| VH62CSJU | Martin | Functional Design | 1 | 2024 | Clojure | no |
| SB8K9MWS | Martin, Martin | Agile Principles, Patterns, and Practices in C# | 1 | 2007 | C# | no |
| E3BHLR7J | Feathers | Working Effectively with Legacy Code | 1 | 2005 | C++/Java | no |
| B3AT5FGZ | Langr | Modern C++ Programming with Test-Driven Development | 1 | 2013 | C++11 | no |
| UMB8WMHU | Khorikov | Unit Testing: Principles, Practices, and Patterns | 1 | 2020 | C# | no |
| QXH3SPVJ | Meszaros | xUnit Test Patterns | 1 | 2007 | - | no |
| BE9E2VCM | Tulach | Practical API Design | 1 | 2008 | Java | no |
| 9J4UT9HI | Meyer | Object-Oriented Software Construction | 2 | n.d. | Eiffel | no |
| EER8FHHP | Fowler | Refactoring | 1 | 1999 | Java | no |
| XGYGNVDS | Thomas, Hunt | The Pragmatic Programmer | 2 | 2020 | - | no |
| SLWGSHSA | McConnell | Code Complete | 2 | 2004 | - | no |
| 97PAZIF5 | Pugh | Interface-Oriented Design | 1 | 2006 | - | no |
| DAREE3V8 | Sharvit | Data-Oriented Programming | 1 | 2022 | - | no |

Kent Beck's Test-Driven Development by Example has a PDF in the books folder, but no Zotero item was found for it.
The library also holds domain-driven design books (6ZGVTRJL, LTCHC9F4, VMU2N6GT, 8Q55QGBK, 7S6P9779, 67KHBUW8) and
other pattern books (26MHDXM6, 4SMAF6XH, EK52FL6J, IBXZ2S82, CTMKT774, YQJIJ8LR); they were not mapped.

### Papers

| Key | Authors | Title (short) | Year | Use | ZS |
|---|---|---|---|---|---|
| GPKJSG32 | Liskov | Data abstraction and hierarchy | n.d. | substitution principle | yes |
| UGQWJKIX | Liskov, Wing | Behavioral subtyping using invariants and constraints | 1999 | LSP formalised | yes |
| UFGN574G | Meyer | Applying "design by contract" | 1992 | preconditions as bugs | yes |
| J587DI5P | Larman | Protected variation: the importance of being closed | 2001 | OCP, YAGNI | yes |
| 3GFAZGYA | Stroustrup | Software development for infrastructure | 2012 | type-rich, zero-overhead | yes |
| 2TD4M8MA | Stroustrup | Evolving a language in and for the real world (HOPL III) | 2007 | history | yes |
| 8TPJ9QS5 | Stroustrup | Thriving in a crowded and changing world (HOPL IV) | 2020 | history | yes |
| SAW2SC77 | Drepper | How to write shared libraries | 2011 | ABI, DSOs | yes |
| GJJJWWWY | Meyers, Alexandrescu | C++ and the perils of double-checked locking | 2004 | singletons | yes |
| KYNG7FTN | Bell et al. | teqp (thermodynamics library paper) | 2022 | variant over ABC | yes |

## 2. Structure of the core books

Only the books a guide would lean on. Pages printed.

- **Iglberger, C++ Software Design (47ZM2268).** 39 numbered guidelines in 11 chapters: Ch1 the art of software
  design (G1-G5: dependencies, design for change p11, interface segregation p24, testability p28, extension and the
  OCP p35); Ch2 abstractions (G6 LSP p44, G7 base classes and concepts p52, G8 overload sets p56, G9 ownership of
  abstractions and the DIP p62, G10 architecture document p74); Ch3 purpose of patterns (G11-G14, p80-97); then one
  chapter per pattern, each giving a classic and a modern (value-based or compile-time) form: Visitor (G15-G18,
  p102-133), Strategy and Command (G19-G23, p140-197), Adapter, Observer, CRTP (G24-G27, p198-241), Bridge,
  Prototype, External Polymorphism (G28-G31, p250-278), Type Erasure (G32-G34, p298-338), Decorator (G35-G36,
  p348-372), Singleton (G37-G38, p380-385), G39 p405.
- **Davidson and Gregory, Beautiful C++ (EAYT2EKJ).** 30 C++ Core Guidelines in five sections of six: bikeshedding
  (P.2 p3, F.51 p13, C.45 p23, C.131 trivial getters p31, ES.10 p41, NR.2 p49); don't hurt yourself (P.11 p61, I.23
  p71, I.26 cross-compiler ABI p79, C.47 p87, CP.3 p97, T.120 p107); stop using that (I.11 p121, I.3 singletons
  p129, C.90 p139, ES.50 p149, E.28 p159, SF.7 p169); use this new thing properly (F.21 p181, Enum.3 p193, ES.5
  p201, Con.5 p213, T.1 p225, T.10 p235); write code well by default (P.4 p247, P.10 p259, I.30 p267, ES.22 p275,
  Per.7 p285, E.6 p293).
- **Grimm, C++ Core Guidelines Explained (JWVXD5TM).** Follows the Guidelines' sections: philosophy p7, interfaces
  p15, functions p27, classes p53, enumerations p131, resource management p139, expressions p165, performance p213,
  concurrency p231, error handling p279, constants p293, templates p301, C-style p375, source files p383, standard
  library p397, architecture p423, non-rules and myths p427, profiles p437, GSL p441; appendices on concepts p453
  and contracts p457.
- **Meyers, Effective C++ 3rd (2QFA2WW7).** 55 items in 9 chapters: accustoming (1-4, p11), constructors and
  assignment (5-12, p34), resource management (13-17, p61), designs and declarations (18-25, p78), implementations
  (26-31, p113), inheritance and OO design (32-40, p149), templates and generic programming (41-48, p199), new and
  delete (49-52, p239), miscellany (53-55, p262).
- **Meyers, Effective Modern C++ (5I6XNR8A).** 42 items in 8 chapters: deducing types (1-4, p9), auto (5-6, p37),
  moving to modern C++ (7-17, p49), smart pointers (18-22, p117), rvalue references, move and forwarding (23-30,
  p157), lambdas (31-34, p215), concurrency (35-40, p241), tweaks (41-42, p281).
- **Meyers, More Effective C++ and Effective STL (H5KWXI9G).** In the digital collection; cited as MEC++ and ESTL
  with the collection's labels (B and C plus the original printed page). MEC++ 35 items in 6 chapters (1996); ESTL
  50 items in 7 chapters (2001).
- **Sutter and Alexandrescu, C++ Coding Standards (RFQVWBNQ).** Items 0-100 in 12 sections: organisation (0-4,
  p1), design style (5-13, p11), coding style (14-24, p27), functions and operators (25-31, p45), class design and
  inheritance (32-46, p55), construction, destruction and copying (47-56, p85), namespaces and modules (57-63,
  p103), templates and genericity (64-67, p119), error handling and exceptions (68-75, p129), STL containers (76-83,
  p149), STL algorithms (84-89, p159), type safety (90-100, p173).
- **Reddy, API Design for C++ 2nd (5SJ3WVIB).** 15 chapters: introduction p1, qualities p25, patterns p81, design
  p123, styles p179, C++ usage p209, C++ revisions (C++11 to C++23) p251, performance p329, concurrency p367,
  versioning p383, documentation p415, testing p443, Objective-C and Swift p487, scripting p501, extensibility p533.
- **Lakos, Large-Scale C++ Vol. I (THEZ5SYQ).** Ch0 motivation p1, Ch1 compilers, linkers, components p123, Ch2
  packaging and design rules p269, Ch3 physical design and factoring p495.
- **Lakos et al., Embracing Modern C++ Safely (UZJS4DY4).** C++11/14 language features rated safe (Ch1),
  conditionally safe (Ch2) or unsafe (Ch3), each feature in fixed sections: description, use cases, potential
  pitfalls, annoyances, see also.
- **Turner, C++ Best Practices (L9HH7BUX).** About 50 short numbered chapters, each with exercises.
- **Stepanov and McJones, Elements of Programming (GHI66CNC).** 12 chapters plus an appendix on the C++ subset.
- **Cukic, Functional Programming in C++ (37U6CFXG).** 13 chapters: introduction p1, getting started p21, function
  objects p45, creating new functions from old p71, purity p100, lazy evaluation p122, ranges p142, functional data
  structures p158, algebraic data types and pattern matching p174, monads p199, template metaprogramming p226,
  concurrent systems p248, testing and debugging p274.
- **Gamma et al., Design Patterns (8U6RYP27).** Introduction p1, case study p33, then the catalogue: creational
  p81 (5), structural p137 (7), behavioural p221 (11), conclusion p351.
- **Vandevoorde, Josuttis, Gregor, C++ Templates 2nd (GDH49ERA).** Part I the basics (Ch1-11, p1), Part II
  templates in depth (Ch12-17, p175), Part III templates and design (Ch18-28, p367: polymorphism p369, traits p385,
  templates and inheritance p489, bridging static and dynamic polymorphism p517, typelists p549, discriminated
  unions p603, expression templates p629), appendices p663 (concepts App E p739).
- **Pikus, Hands-On Design Patterns with C++ (BZYMMZ22).** 18 chapters on idioms and patterns in C++17 form,
  from inheritance p7 and templates p22 through type erasure p102, CRTP p162, local buffer optimisation p205,
  policy-based design p327 to Visitor p413.

## 3. Topic map

Each topic gives Kenneth's convention, the sources with their place, and a fit note. "Fit" refers to the convention.

### a. Value semantics and regular types

Convention: value semantics, regular types, defaulted `<=>`, aggregates with designated initializers.

- Stepanov and McJones, EoP Ch1: values p2, objects p4, regular types p7 (read: equality, assignment, destructor,
  default and copy construction, total ordering), regular procedures p8 (read), concepts p10. The foundation text.
- Stepanov and Rose, FM2GP Ch10.4 p183-184 (read): Regular and Semiregular as concepts with axioms.
- Iglberger G22 Prefer value semantics over reference semantics p176-186 (read): reference semantics makes code
  harder to reason about; G23 value-based Strategy and Command p186-197.
- Sutter 32 p56 (know what kind of class you write), 33 minimal classes p57, 41 data private except aggregates p72,
  79 store values and smart pointers in containers p154.
- Meyers EC++ Item 19 class design is type design p84; Item 18 interfaces easy to use correctly p78 (read).
- Beautiful C++ C.131 avoid trivial getters and setters p31; P.10 prefer immutable data p259; C.45 p23.
- Grimm Ch5 concrete types p58, default operations p60, copy and move p78; Ch12 constants and immutability p293.
- Stroustrup, Tour 1st Ch4 concrete types p34; TC++PL4 Ch17 p481.
- Turner: Rule of 0 p44, Prefer Spaceships p124, Designated Initializers p132, const Everything p21.
- Josuttis C++20 Ch1 `<=>` p1, 21.5.1 designated initializers p660; Fertig Ch6 `<=>` p175, Ch8 aggregates and
  designated initializers p223; Josuttis C++17 Ch4 aggregate extensions p33, Ch5 copy elision p39.
- Martin, Functional Design Ch1 immutability p3; Cukic Ch5 purity p100.
Fit: strong support. Coverage good.

### b. Type erasure and value-based run-time polymorphism; the cost of virtual hierarchies

Convention: type-erased value wrappers, not exposed virtual hierarchies.

- Iglberger Ch8: G32 consider replacing inheritance hierarchies with Type Erasure p298, G33 optimisation (small
  buffer, manual dispatch) p318, G34 setup costs of owning wrappers p333, non-owning form p336-338; G31 External
  Polymorphism p278; G36 run-time vs compile-time decorator p367-372. The main source.
- Pikus HoDP Ch6 Type Erasure p102, when to use p114, overhead p117.
- C++ Templates 2nd Ch22 Bridging static and dynamic polymorphism p517, 22.4 type erasure p523.
- MEC++ Item 24 costs of virtual functions, MI, RTTI (B113).
- Cukic Ch9 sum types via inheritance p176 vs via `std::variant` p179.
- Reddy 2nd Ch2 add virtual functions judiciously p48.
Fit: strong support from Iglberger and Pikus; the classic books assume virtual hierarchies (see Disagreements).
Gap: Sean Parent's talks, the origin of the idea, are not in the library.

### c. Free functions over members and inheritance; static dispatch

Convention: free functions; `std::variant` + `std::visit`, overload sets, concepts; no exposed virtuals.

- Meyers EC++ Item 23 Prefer non-member non-friend functions p98-102 (read: increases encapsulation, packaging
  flexibility and extensibility), Item 24 p102; Sutter 44 p79 (same advice), 57 namespaces and ADL p104.
- Iglberger G8 the power of free functions p56; G9 dependency inversion via overload sets p72; G15 adding types or
  operations p102; G16-G17 Visitor and `std::variant` p112-132 (shortcomings p132); G18 Acyclic Visitor p133.
- Iglberger G26-G27 CRTP p225-241 (with a section on CRTP vs C++20 concepts); C++ Templates 2nd Ch21 p489 (CRTP,
  mixins); Pikus HoDP Ch8 CRTP p162; Nesteruk Ch1 CRTP p5, mixins p6; Barton and Nackman (the trick's origin).
- Josuttis C++17 Ch16 `std::variant` p149; Josuttis C++23 Ch6 deducing `this` p49 (replaces most CRTP).
- Sutter 64 blend static and dynamic polymorphism judiciously p120; EC++ Item 41 implicit interfaces and
  compile-time polymorphism p199-203 (read).
- Pikus HoDP Ch18 Visitor and multiple dispatch p413, modern p437, compile-time p447; MC++D Ch10-11 p235, p263.
- Reddy 2nd Ch7 variant p298; Ch15 Visitor p554, CRTP p562.
Fit: strong support.

### d. Error handling

Convention: `std::expected` composed with `and_then`/`transform`/`or_else`; nothing throws; preconditions are bugs
(assert); validate at the boundary; no exception across a foreign-language boundary.

- `std::expected`: Josuttis C++23 Ch8 p77 and Ch9 monadic operations for optional and expected p93; Cukic 9.x
  hand-rolled `expected<T, E>` p186-189 (read) and 10.5.2 `expected` as a monad p214 (read: composed with `mbind`
  in a pipeline); Reddy 2nd Ch4 error handling p173-176 (read: takes no side between error codes and exceptions;
  mentions `std::expected` since C++23 p175) and Ch7 expected values p323; Iglberger G22 on `std::optional` p185.
- Exceptions as the default: Sutter 72 Prefer exceptions to report errors p140 (read); Core Guidelines E.2 via
  Grimm p282 (read); Clean Code "Prefer exceptions to returning error codes" p46 and Ch7 error handling p103.
- When you cannot throw: Grimm E.25-E.27 p288-290 (read: simulate RAII, fail fast, error codes systematically).
- Preconditions as bugs: Sutter 68 Assert liberally p130-131 (read: programming errors are for assert, not
  exceptions); Sutter 70 errors vs non-errors p134 (read); Meyer, Applying design by contract p44 (read: an
  assertion violation is the manifestation of a bug); Reddy 2nd Ch12 assertions p469, contract programming p470;
  Grimm App C contracts p457, Ch20 GSL assertions p441; Mak (MEAP v4) 6.3 programming by contract; Meyer OOSC.
- Policy and boundaries: Sutter 69 consistent error policy p132 (read: change mechanisms only at module
  boundaries); Sutter 62 don't let exceptions propagate across module boundaries p114, 63 portable types in module
  interfaces p116; Beautiful C++ I.26 C-style subset for a cross-compiler ABI p79; Drepper, exceptions across DSOs
  (pdf 22); Beautiful C++ E.28 avoid error handling on global state p159; MEC++ Item 34 combine C++ and C (B270).
- Costs and safety: MEC++ Item 15 cost of exception handling (B78); EC++ Item 29 exception-safe code p127; Reddy
  2nd p176 (read: exception guarantees).
Fit: partial. `std::expected` is covered as a feature (Josuttis, Reddy) and as a monad (Cukic), but every general
guideline book in the library prefers exceptions. None argues for a library that never throws. Validation at the
boundary appears only implicitly (Sutter 69, Grimm's remark that boundaries are where to handle exceptions p282).

### e. constexpr

Convention: constexpr by default in the computational core.

- Meyers EMC++ Item 15 Use constexpr whenever possible p97-103 (read summary p103).
- Turner: constexpr Everything p25, consteval/constinit p126.
- Beautiful C++ Con.5 p213.
- Grimm Ch12 constexpr p298, Ch13 constant expressions p356.
- Lakos et al. EMC++S: constexpr functions p257, variables p302, C++14 relaxed rules p959; Potential pitfalls p295
  (compiler limits), "Prematurely committing to constexpr" p297 and "Overzealous use" p298 (read).
- Josuttis C++20 Ch18 compile-time computing p601; Fertig Ch12 p301; C++ Templates 2nd Ch8 p123.
Fit: supported, with one dissent (EMC++S; see Disagreements).

### f. Ownership

Convention: values first, `unique_ptr` for indirection, `span`/`string_view` for non-owning parameters, return by
value, no raw owning pointers.

- EMC++ Items 18-22 p118-147 (read summaries): `unique_ptr` p118, `shared_ptr` p125, `make_unique` p139, Pimpl
  p147; Item 41 pass by value p281-292 (read).
- Grimm Ch4 parameter passing p32, ownership p38, return p42; Ch7 smart pointers p150, smart pointer parameters
  p156; Ch20 GSL views and owners p441.
- Beautiful C++ I.11 never transfer ownership by raw pointer p121; F.21 return a struct or tuple p181; E.6 RAII p293.
- Turner: Don't return raw pointers p88, No more new p92.
- Pikus HoDP Ch3 memory ownership p50, Ch5 RAII p78; Sutter 13 RAII p24, 25 parameters p46.
- Josuttis C++20 Ch9 spans p295; C++17 Ch19 string views p185; Fertig 10.4 span p272; Reddy 2nd string views p291.
- Josuttis C++23 Ch16 `mdspan` p283 (relevant to numerical APIs on multidimensional data).
- Iglberger G22 (read: smart pointers fix holes torn by reference semantics, p182).
Fit: strong support.

### g. Generic programming, concepts, templates as an API

- Stepanov: EoP throughout (concepts p10); FM2GP Ch7 deriving a generic algorithm p111, Ch10 p177.
- C++ Templates 2nd: Ch11 generic libraries p157, Ch18 polymorphic power of templates p369, App E concepts p739.
- Iglberger G7 base classes and concepts p52, G3 minimising requirements of template arguments p27, G9
  dependency inversion via templates p72.
- Beautiful C++ T.1 p225, T.10 specify concepts for all template arguments p235, T.120 TMP only when needed p107.
- Grimm Ch13 template interfaces p305, definitions p320, hierarchies p330, metaprogramming p336; App B p453.
- Josuttis C++20 Ch3-5 concepts p33-87; Dargo, four ways to use concepts p12; Fertig Ch1 p17.
- Turner: Don't be afraid of templates p40, if constexpr over SFINAE p64, constrain with concepts p67,
  de-template-ize p71.
- Reddy 2nd Ch5 template-based APIs p189, Ch6 templates p220 and explicit instantiation p224, Ch7 concepts p316.
- Lakos Vol. I 1.7.7-1.7.9 constrained templates vs interface inheritance p230-234.
- Stroustrup TC++PL4 Ch23-24 p665-699, Ch27 templates and hierarchies p759, Ch29 a matrix design p827 (a numerical
  example); Tour 1st Ch5 p59. C++ Templates 2nd Ch27 expression templates p629 (the classic technique for
  numerical array libraries).
- Barton and Nackman: generic design for scientific code (1994, pre-standard).
Fit: strong support.

### h. Algorithms over raw loops; ranges and pipelines; tasks over raw synchronisation

- Algorithms: ESTL Item 43 prefer algorithm calls to hand-written loops (C181); Sutter 84 p162; Turner p38; Roth
  pdf128; Toth (whole book; printed = pdf - 6); TC++PL4 Ch32 p927; Tour 1st Ch10 p107.
- Function objects and purity: ESTL Items 38-42 (C162-C177), Item 39 pure predicates (C166); Sutter 87 p168.
- Ranges and pipelines: Josuttis C++20 Ch6-8 p115-199; Josuttis C++23 Ch10-13 views p105-231; Fertig Ch3 p107;
  Cukic Ch7 ranges p142 (range-v3) and Ch2.3 composability p36, Ch4 composition.
- Tasks and futures: EMC++ Item 35 Prefer task-based programming to thread-based p241-245 (read); Item 39 p262;
  Williams Ch4 futures p72-115 (4.4.1 functional programming with futures p99), Ch10 parallel algorithms p327;
  Josuttis C++17 Ch22 parallel algorithms p259; Tour 1st Ch13 tasks p142, futures p147; Cukic Ch12 p248, futures
  as monads p219; Grimm Ch10 p231, message passing p269; Beautiful C++ CP.3 p97.
Fit: strong support. No Sean Parent ("no raw loops", "no raw synchronisation primitives").

### i. SOLID, dependency inversion via concepts or function parameters; simplicity, YAGNI

Convention: SOLID applied functionally; no abstraction without two concrete current uses.

- Iglberger G2 design for change p11 and "Avoid premature separation of concerns" p22-23 (read: if you do not know
  what change to expect, wait, then refactor); G5 OCP p35, compile-time extensibility p39, "Avoid premature design
  for extension" p41-42 (read: YAGNI); G6 LSP p44; G3 ISP p24; G9 DIP p62, via templates and overload sets p72.
- Larman, Protected variation p91 (read: speculative future-proofing can cost more than reworking a simple design).
- Martin: Clean Architecture SRP p61, OCP p69, LSP p77, ISP p83, DIP p87, FP p49; Functional Design Ch12 SOLID in
  a functional language p125 (DIP p152); Agile PPP SRP p115, OCP p121, LSP p135, DIP p153, ISP p163.
- Liskov, Data abstraction and hierarchy (pdf 7) and Liskov and Wing 1999 for the LSP.
- Simplicity: Sutter 6 correctness, simplicity, clarity first p13, 8 don't optimise prematurely p16, 9 don't
  pessimise prematurely p18; Roth Ch3 KISS and YAGNI pdf40; Langr Ch6 simple design p141; Clean Code simple design
  p172; Beautiful C++ T.120 p107.
- Reddy 2nd Ch4 SOLID p157, LSP p159, OCP p163; Ch2 minimally complete p42; Nesteruk Ch1 SOLID p8, DIP p24; Roth
  Ch6 pdf144-174.
Fit: supported. The "two concrete uses" threshold itself is not stated in any source read; Iglberger and Larman
give the reasoning (wait until the change is known). Fowler's Refactoring (EER8FHHP) is the usual home of the
"rule of three"; not checked here.

### j. Design patterns: coverage and form

- GoF (8U6RYP27): all 23. Inheritance and object composition; templates noted as an alternative (p21-22;
  Strategy p319).
- Iglberger (47ZM2268): Visitor, Strategy, Command, Adapter, Observer, CRTP, Bridge, Prototype, External
  Polymorphism, Type Erasure, Decorator, Singleton. Both forms; the modern one value-based (`std::variant`,
  `std::function`, type erasure) or compile-time.
- Pikus HoDP (BZYMMZ22): RAII, type erasure, SFINAE, CRTP, ScopeGuard, factories, Template Method and NVI,
  Singleton, policy-based design, Adapter, Decorator, Visitor. Mostly templates and values; classic forms first.
- Nesteruk (7U8MK2BC): the GoF catalogue plus a Maybe monad. Classic inheritance, with functional and static
  variants (functional factory p59, static decorator p119).
- MC++D (YCXI2FXY): policies, functors, Singleton, smart pointers, factories, Visitor, multimethods. Template
  metaprogramming (C++98).
- Reddy 2nd (5SJ3WVIB): Pimpl, Singleton vs dependency injection, factories, Proxy, Adapter, Facade, Observer;
  Visitor and CRTP in Ch15. Mostly inheritance; templates noted.
- EC++ Item 35 (p169-177, read): Template Method (NVI) and Strategy, through virtual functions, function pointers
  and `tr1::function`.
- Agile PPP (SB8K9MWS): Template Method and Strategy p311, Visitor p543 and others. Inheritance (C#).
- Martin, Functional Design (VH62CSJU) Ch16: the GoF patterns reviewed in functional form p229.
- Feathers (E3BHLR7J): not patterns but seams p29, Extract Interface p362, Template Redefinition p408; link and
  template seams suit header-only C++.

### k. API design: naming, `[[nodiscard]]`, header-only, ABI

- General API quality: Reddy 2nd Ch2 qualities p25 (hide implementation p31, minimally complete p42, easy to use
  p50, difficult to misuse p51, loosely coupled p65), Ch4 function design p167, naming p168, parameters p169;
  EC++ Item 18 p78 (read); Turner "interfaces hard to use wrong" p78, stronger types p84; Beautiful C++ I.23 few
  arguments p71, P.4 statically type safe p247; Stroustrup 2012 type-rich programming p50-52; Tulach (Java).
- `[[nodiscard]]`: Turner Item 34 Use `[[nodiscard]]` liberally p81-82 (read); Josuttis C++17 7.1 p55; C++20
  21.6.3 `[[nodiscard]]` with a reason p670.
- Header-only: little. Reddy 2nd Ch7 p291 (inline variables make header-only libraries easier); Lakos Vol. I p162
  (in passing); Reddy Ch6 explicit instantiation p224. No source treats header-only library design.
- Physical design and compile-time dependencies: Lakos Vol. I Ch3 cyclic dependencies p592, levelisation p602,
  compile-time dependencies p773, insulation p790; EC++ Item 31 p140-148 (read); Sutter 43 Pimpl p76.
- ABI and versioning: Reddy 2nd Ch10 p383, binary compatibility p396, inline namespaces for versioning p407, Ch6
  exporting symbols p244; Beautiful C++ I.26 p79; Drepper (SAW2SC77); Stevanovic (2W48IKAZ).
- Naming conventions: Reddy 2nd p168; Clean Code (Java); none on standard-library-style naming as such.
Fit: partial; header-only design and standard-library naming conventions are gaps.

### l. Testing and testability

- Iglberger G4 design for testability p28 (test private member functions p28, "separate concerns" p32); G38
  singletons for change and testability p385.
- Reddy 2nd Ch12 p443: testable code p459, stubs and mocks p462, assertions p469, contracts p470.
- Lakos Vol. I 2.14 hierarchical testability requirement p437.
- Cukic Ch13 testing pure functions p276, property-based testing p280.
- Langr (C++ TDD) Ch5 test doubles p105, Ch6 incremental design p141, Ch9 threading p239.
- Feathers seams p29 (link and template seams suit header-only C++).
- Williams Ch11 testing concurrent code p339; Turner automated tests p5, compiler warnings p9.
- Khorikov; Meszaros; Clean Architecture Ch28 test boundary p249; Functional Design Ch13 p183.
Fit: supported. `static_assert` tests of constexpr code appear only in passing.

## 4. Disagreements and outdated items

### Disagreements

1. **Inheritance hierarchies vs value semantics.** GoF builds its patterns on inheritance and object composition
   ("Program to an interface, not an implementation", p18; "Favor object composition over class inheritance", p20),
   and treats parameterized types as an aside (p21-22; Strategy note on template parameters p319). Sutter 36
   (abstract interfaces p62), 37 (substitutability p64) and 90 (avoid type switching, prefer polymorphism p174) and
   MEC++ Item 33 (make non-leaf classes abstract, B258) follow that line. Against it: Iglberger G22 (read) says
   most GoF patterns rest on reference semantics and should be implemented with value semantics (p186), and G32
   replaces hierarchies with type erasure (p298); Turner says C++ is multi-paradigm and rigid OO misses its best
   features (p17, read); Cukic sets sum types via `std::variant` beside inheritance (p176-179). Iglberger G12
   (p89) reconciles the two: a pattern is the dependency structure, not its OO implementation. Sutter 64 (p120)
   and EC++ Item 41 (p199-203, read) already present templates as a second kind of polymorphism. For the guide:
   the convention (type-erased values, no exposed hierarchies) has Iglberger and Pikus behind it; the older books
   should be cited for the substitution and interface rules, which apply to concepts as well (Iglberger G7, p52).
2. **`std::function` as the value-based Strategy.** Iglberger G23 (p186-197, read) uses `std::function` as the
   standard value-based Strategy and Command. Turner (Item 40, p96, read) advises avoiding `std::bind` and
   `std::function` because they can add considerable compile-time and run-time overhead, and prefers lambdas and
   templates. Both are compatible with the convention: a template parameter where the type is known at compile
   time (zero overhead), a type-erased wrapper where it is not.
3. **Exceptions vs error values.** Sutter 72 (p140, read) prefers exceptions to error codes because error codes can
   be silently ignored and do not propagate; Core Guidelines E.2 (Grimm p282, read) throws when a function cannot
   do its task; Clean Code prefers exceptions (p46). The Guidelines' fallback when you cannot throw is error codes
   used systematically (Grimm, E.27, p290, read). Reddy takes no side (p174, read) and points to `std::expected`
   (p175). Cukic (p214) and Josuttis C++23 (Ch8-9) present `expected` with monadic composition, which answers
   Sutter's two objections: `[[nodiscard]]` stops silent ignoring (Turner p81), and `and_then` propagates. No
   source in the library argues for a library that never throws; the guide will have to argue it itself (no
   exceptions in constexpr evaluation before C++26, Emscripten builds, a foreign-language boundary) and cite the
   gap in Section 5.
4. **What a precondition violation is.** Sutter 68 (p130-131, read) and Meyer 1992 (p44, read) treat it as a bug,
   for assert. Sutter 70 (p134, read) counts a precondition violation as an error that the callee is responsible
   for validating, except for programming errors inside one module, which are asserts. The convention sides with
   68 and Meyer at the public API only if "precondition" is kept to what the caller can check; external input is
   validated, not asserted. The guide should state that split explicitly.
5. **Pass by reference to const vs by value.** EC++ Item 20 (p90, read) prefers reference to const; EMC++ Item 41
   (p292, read) passes by value parameters that are cheap to move and always copied. C++ Templates 2nd Ch7 (p105)
   and Sutter 25 (p46) give the fuller decision. For numerical code with built-in or small `real` types, by value
   is the default either way; for Boost.Multiprecision types the decision matters.
6. **constexpr by default.** EMC++ Item 15 ("whenever possible", p97) and Turner ("constexpr everything", p25)
   support it. Lakos et al. (EMC++S, p297-298, read) warn that marking a function constexpr commits the interface
   and the implementation to the constexpr subset, and that heavy compile-time evaluation in headers costs every
   including translation unit. That cost is sharper for a header-only library. C++20 and C++23 relax the subset
   (Josuttis C++20 Ch18), which weakens the first objection but not the second.
7. **Design for extension vs YAGNI.** GoF and the OCP chapters (Martin, Agile PPP p121; Clean Architecture p69)
   design for extension up front. Iglberger G2 and G5 (p22-23, p41-42, read) and Larman (p91, read) say to wait
   until the kind of change is known. The convention ("no abstraction without two concrete uses") is the stricter
   form of the second.
8. **Singleton.** GoF presents it as a creational pattern (p127); MC++D Ch6 (p129) engineers it. Iglberger G37
   (p380) calls it an implementation pattern that does not manage dependencies; Beautiful C++ I.3 avoids it (p129);
   Reddy 2nd weighs it against dependency injection (p96); Meyers and Alexandrescu (2004) show its thread-safety
   trap.
9. **`final`.** EMC++S rates `final` unsafe (p1007): misuse would outnumber valid uses. Not checked against the
   other books; marginal for a library without hierarchies.

### Decisions (2026-12-13)

The user's decisions on the nine disagreements, for the guide. A brief may reopen any of them with an argument the
decision missed; it brings that argument to the user rather than changing the rule.

1. **Value semantics.** Type-erased values and static dispatch, no exposed hierarchies. The older books are cited
   for their substitution and interface rules, which apply to concepts too.
   After the polymorphism-and-patterns brief (2026-12-13; `.planning/research/cpp-guide/polymorphism-and-patterns.md`,
   local):
   - Rejected: "abstract interfaces are the cheapest run-time inversion" (Sutter and Alexandrescu, Lakos, C++
     Templates). A type-erased wrapper is an ordinary class, so its clients compile once in a `.cpp`, and it crosses
     a DLL boundary under the same conditions as a vtable (same compiler and header version; the module stays
     loaded). For parameters, Iglberger's non-owning wrapper (G34, pp. 335-338, box p. 346) is a void pointer and a
     function pointer. Across compilers neither form is safe: a C interface (decision 3). What remains for an
     interface is convenience, and the user prefers avoiding inheritance at a small cost.
   - Kept: an interface someone else owns (a framework's base class, `std::pmr::memory_resource`) is implemented in
     a final class and hidden behind a value.
   - Wording: type erasure is not zero-overhead (an indirect call, an allocation beyond the small buffer, deep
     copies; C++ Templates 22.6). It is chosen for its value semantics, at a small cost the user accepts, and only
     where the choice of type is made at run time; "zero-overhead" refers to the static mechanisms.
2. **`std::function`.** A template parameter where the type is known at compile time; a type-erased wrapper where
   it is not. Refined after the polymorphism-and-patterns brief (2026-12-13):
   - A callable is taken as a template parameter, and stored in `std::move_only_function` (C++26:
     `copyable_function` where copies are needed).
   - A parameter that is not kept is never an owning wrapper: a template parameter, or a non-owning wrapper
     (`std::function_ref` in C++26; hand-written in C++23, Iglberger G34); a non-owning wrapper is never stored.
   - Code that throws nothing never calls an empty `std::function` (it throws `bad_function_call`).
   - Confirmed by a build (2026-12-13, `CPP-FEATURE-SUPPORT.md`): libc++ 22, used by the `clang` and `emscripten`
     presets, lacks `std::move_only_function` (and `std::generator`). Where the standard library lacks
     `move_only_function`, a callable is stored in `std::function` and never called while empty.
   - Features are detected by compiling, not by macro: libc++ omits `__cpp_lib_ranges_fold` though `fold_left`
     works, and MSVC 19.52 reports an old `__cpp_constexpr` though P2647 and P2448 work.
3. **Exceptions.**
   - Libraries: exception neutrality is the goal, not a hard rule. A library reports its own failures as
     `std::expected` values, throws nothing of its own, catches nothing of anyone else's, and puts no `noexcept` on
     code that calls user code, so that an exception from a callback or a user type passes through unchanged.
     Numerixx's headers already state this (`deriv.hpp` lines 9 and 1717); its error enumerations name only the
     library's own failures. A library may throw where a check matters and the function has no error channel.
   - Applications: `expected` for failures the caller can handle; an exception where the only sensible response
     is to abandon the operation, caught by one top-level handler. Buonanno (DKUPTY47, 8.5.4, printed p162-163)
     keeps exceptions for developer errors and configuration errors at start-up, never meant to be caught except
     at the outermost level.
   - Nothing crosses a foreign-language boundary.
   Refined after the errors-and-contracts brief (2026-12-13; `.planning/research/cpp-guide/errors-and-contracts.md`,
   local):
   - `noexcept`: libraries follow the Lakos rule (none on a narrow contract or on code that calls user code), and
     use it where a function truly cannot throw and on move operations. Applications may use it freely and accept
     `std::terminate` if something throws.
   - At a foreign-language boundary: catch everything; translate expected failures into the interface's error
     convention; terminate on a contract violation, which is a bug (Lakos Vol. I, pp. 831-833, argues terminate).
   - A library gives at least the basic guarantee when user code throws through it (Abrahams 2000).
   - Constant evaluation is no longer an argument for `expected`: C++26 allows `throw` there (P3068). The other
     arguments remain: neutrality, Emscripten, the error visible in the type.
4. **Preconditions and validation.** The criterion is cost and representability, not who could check:
   - A run-time argument of a public function that is cheap to check is validated. If the function returns
     `expected`, a bad argument is an error value (Numerixx does this: a step that is not positive and finite, a
     negative tolerance, a bracket without a sign change).
   - A function with no error channel (constructor, operator, plain `T` return) gets one, a factory returning
     `expected` or a type that cannot hold the bad value, or throws (see 3).
   - `assert` (later C++26 contracts) is for the library's own invariants, and for conditions too expensive or
     impossible to check (a sorted input to a logarithmic search; `fn` continuous on a bracket), documented as the
     caller's responsibility.
   - A library does not terminate the program over a bad argument; an always-on terminating check is for internal
     invariants, and the program, not the library, should choose what a contract violation does.
   This follows Sutter 70 at a public interface and Sutter 68 and Meyer inside.
   Refined after the errors-and-contracts brief (2026-12-13), answering P0709, Meyer and Sutter 68 ("a precondition
   violation is always a bug"):
   - Validate a condition that can legitimately arise from data (a NaN computed upstream, a tolerance read from
     input); assert one that only a programming mistake can produce (an index or a size the library computed).
     In numerical code a NaN argument is often data, not a bug.
   - Check a condition or assert it, never both (Meyer): a validated condition is part of a wide contract.
   - Count the cost where the check runs: a public function checks once on entry, and internal calls go to
     `detail` functions that trust their arguments, so no check repeats in an inner loop (Lakos, Stroustrup).
5. **Pass by value or by reference to const.** Decided 2026-12-13 after the values-and-types brief
   (`.planning/research/cpp-guide/values-and-types.md`, local):
   - In code generic over a T that may be costly to copy, read-only T inputs are `T const&`.
   - By value only what is known to be cheap: built-in arithmetic types, enumerations, iterators, views, policies,
     small function objects. For concrete types this is Core Guidelines F.16 (by value up to two or three words).
   - A sink (a value the function keeps) is taken by value and moved; forwarding references only to forward.
   - T is returned by value, never as `auto` from arithmetic (expression templates).
   - Costs: an indirection for `double` when the call is not inlined; a parameter that may alias what the function
     writes is copied to a local first.
   - Dissent: C++ Templates 2nd Ch7 (by value by default, measure); Boost.Math takes T by value in its special
     functions and `bisect`, by `const&` in TOMS 748. Numerixx already follows the rule (`derivative` takes
     `T const &x`).
6. **constexpr by default.** Kept. Lakos's first objection (the constexpr subset) is mostly gone in C++23; his
   second applies to heavy compile-time evaluation in public headers, which the guide limits.
   Decided 2026-12-13 after the generic-and-compile-time brief (`.planning/research/cpp-guide/
   generic-and-compile-time.md`, local): constexpr by default, compile-time evaluation by exception.
   - Functions are marked constexpr freely: marking costs nothing until something forces an evaluation, and C++23
     (P2448) removed the remaining risk. On a public function constexpr is a deliberate commitment to callers, since
     removing it breaks them (answering Core Guidelines F.4, "Don't try to make all functions constexpr", and Lakos
     and Meyers on the commitment).
   - A public header forces evaluation at compile time only when the work is fixed by the library (not by a user's
     type or value), passes every toolchain's default step limit without a raised flag, and uses built-in types
     only: a header never forces, even by accident, constant evaluation of a user's class-type arithmetic.
   - Tables by size and type (Lakos's strategies): small fixed tables over built-in types computed in the header;
     larger ones as literal data written by a script kept beside them; tables that depend on the user's type
     computed at run time on first use and cached (Boost.Math's constants; Numerixx's `with_generated`).
   - New compile-time work in a header records a `-ftime-trace` figure for `double` and for one class-type real.
   - Recommended, not required: a "margin build" in CI that runs the `static_assert` tests at a tenth of Clang's
     default step limit, for projects with many such tests.
   - `static_assert` tests cover the same small cases as run-time tests; non-finite results and large cases are
     tested at run time only (they are not portable across compilers: GCC rejects non-finite results, and Clang 23
     broke a Numerixx test that Clang 22 passed).
7. **Design for extension against YAGNI.**
   - The two-uses rule stands. One use may be a written requirement (`REQUIREMENTS.md`, a module's `design.md`);
     the other must be a model in the code. A test double made to create a second use does not count.
   - Publishing an abstraction needs its own reason: users need it. Two internal uses justify an abstraction in
     `detail`, not a public one.
   - Choosing a form that lets an extension come later without breaking callers (a method type parameter with a
     default) is allowed; building the extension early is not.
   - The user may overrule the rule for a future need. Only the user, explicitly: Claude may propose such an
     extension point but says that it overrules the rule. The decision is recorded with the need it serves, in the
     module's `design.md` or the decision record.
8. **Singleton.** Allowed as an implementation pattern in Iglberger's sense (G37), never as a design pattern:
   - Constant global data (`constexpr` tables) is not a singleton and is fine.
   - Libraries hold no mutable global state; dependencies are parameters, with a default where most callers want
     the same one. (Also: each Windows DLL that includes a header-only library gets its own copy of its statics.)
   - Applications may keep a few program-wide services (logger, configuration, memory resource) in the replaceable
     form: a global access point holding a pointer to an interface, set once at start-up, replaceable in tests,
     used at the edge; the computational core takes them as parameters.
   - Never the GoF form (private constructor, static `instance()`).
   To check in the brief: Iglberger's guideline after G37 and its `std::pmr` default resource example.
9. **`final`.** No rule needed in code without hierarchies.

Refinements to the user's conventions, adopted 2026-12-13 after the values-and-types brief:
- Locals are const by default, except a local that is returned (const blocks the move) and data members (const
  breaks assignment); Core Guidelines Con.1 makes the first exception itself.
- Types are regular on a stated domain of well-formed values (Stepanov: `double` is regular except for NaN); the
  guide also says when a type should not be regular (a unique resource; equality that cannot be defined).
- A defaulted `<=>` over floating-point members is only a partial order: where a NaN may occur, sorting or keying
  uses `std::strong_order` or a named comparator.
- Generic code assumes only that a moved-from T can be assigned to or destroyed ("partially formed": Stepanov,
  Parent, P2345R0, Boost.Multiprecision).
- Warnings are errors in CI and in the project's own test targets, never on the library target that users link
  against (Professional CMake; adopted 2026-12-13 after the generic-and-compile-time brief).

Adopted 2026-12-13 after the algorithms-and-composition brief (`.planning/research/cpp-guide/
algorithms-and-composition.md`, local):
- Numerical iteration. An iterative method is a named algorithm: one entry point owns a `while` loop over an
  explicit state. The step is a named function, a transformation for a small state and an action on `State&` for a
  large one (EoP 2.5). The entry point owns the stop test, the iteration cap, the checks after each step and the
  observer; a comment states the loop's invariant and why it terminates (a decreasing quantity or the cap). The result
  carries the value, its error bound and why it stopped; errors leave through `std::unexpected`. No view pipeline,
  fold, `std::generator` or recursion: a fold cannot stop early, a coroutine is not constexpr and allocates its frame,
  libc++ lacks `std::generator`, and C++ guarantees no tail calls. Numerixx's `roots` `detail::run` meets this.
- "No raw loops" means Parent's definition: no loop that implements a nameable algorithm outside a function named
  for it. In order: a standard algorithm, a known algorithm as a named function, a new named function. A range-based
  `for` stays fine for a simple for-each (Meyers, Sutter, Cukic).
- "Pass state in, return it out" gives way to an update in place through a reference for a large state, such as a
  multiprecision one (EoP, Cukic).
- Locals are const by default with a third exception: a loop's state and its counters.
- Range views: used where they are built and consumed at once, read-only, never stored, never written through a
  filter (Josuttis); zero-cost only in optimised builds (Romeo), so numerical inner loops use named algorithms or
  loops. This is about range views only: `operator|` as a general composition syntax stays the user's convention,
  including pipe adaptors for `std::optional` and `std::expected` (`r | and_then(f) | or_else(g)`), the C++
  counterpart of C# extension methods. Design note for the guide, not yet researched: the adaptor is a closure object
  in the library's namespace with `operator|` as a hidden friend, so that ADL finds it through the closure's type
  (as the ranges adaptors do); an `operator|` on two standard types alone cannot be found by ADL.
- Rejected: Stepanov's "a single variety of interface would be a false economy" against public numerical APIs on
  `std::span<T const>` and `mdspan`; a genuinely generic sequence algorithm takes ranges, under the two-uses rule.
- Rejected: `std::async` (Grimm) as the default for tasks (Parent and Meyers criticise it). The library core runs on
  the caller's thread with no locks and no mutable statics; applications use tasks, and `std::jthread` with a stop
  token only where a thread is unavoidable. `std::execution` (C++26) is in no standard library yet.

Adopted 2026-12-13 after the principles-and-API brief (`.planning/research/cpp-guide/principles-and-api.md`, local):
- Pipe adaptors (the brief's rules P1-P10): a pipe verb means exactly the member call (`x | and_then(f)` is
  `x.and_then(f)`), built as a closure object with a constrained hidden-friend `operator|`, never with
  `range_adaptor_closure`. Their purpose is the user's own verbs, the extension-method idea (`ensure(pred, err)`,
  `tap(log)` and the like); the standard verbs get pipe versions only as part of such a set, so that a pipeline
  reads uniformly, never merely to re-spell the members (P0798 chose members; Reddy's "one way"). No pipeline
  operator is coming to the language (P2011 needs revision; P2672 found no consensus). To test on the five
  toolchains with a spike before the guide relies on P2-P7.
- Approval of headers: every change under `include/` is still proposed and approved by the user (everything there
  ships, and the user wants to understand the code); the full API process (`PHASE<n>_API.md` and its three
  reviewers) applies to declarations outside `detail`. Reddy and Abseil review only the public API (the brief's
  rule 29).
- One public entry header per module, with internal headers allowed behind it (Lakos's components; the brief's rule
  19). Nothing changes now; it allows a module's header to be split later, with the user's approval.
- The shared core: a second use is necessary but not sufficient; code moves into the shared core only when both
  modules mean the same thing by it, otherwise each keeps its own copy (Fowler's rule of three, Lakos's deliberate
  redundancy).
- SRP is stated under two names: one reason to change per module (Martin), one task per function (Sutter and
  Alexandrescu).
- Comments: API documentation says what (purpose, inputs, results, errors, complexity); implementation comments say
  why (Reddy).
- Tests: every new behaviour still gets a test (in numerical code little is trivial, and a `static_assert` test is
  cheap), against Khorikov's cost argument.
- Kept, as already answered by the decisions: the two-uses rule for a library (decision 7 and its overrule),
  standard-library naming (Boost and the Core Guidelines; consistency with `std::`), no interfaces for testability
  (template and callable parameters are seams), constexpr as a commitment (decision 6).

Decided 2026-12-13 after a quick strong-types brief (`.planning/research/cpp-guide/strong-types.md`, local), at the
user's request:
- Strong types for values whose role could be confused with another of the same type (swappable parameters,
  identifiers and indices, counts, absolute against relative tolerances), argued by correctness, not speed. The
  aliasing gain is real under GCC and Clang on non-MSVC targets, but cl, clang-cl and Clang on MSVC targets do no
  type-based alias analysis by default (a local experiment and the Clang manual). Dimensional quantities belong to a
  units library; generic numerical algorithms take the plain type and callers wrap at their edge.
- Explicit construction is the default, accepting that the MSVC x64 ABI returns a type with a user-provided
  constructor through memory from a call that is not inlined.
- The user prefers Fahller's `strong_type` (BSL-1.0), whose modifiers are Iglberger's "skills", where a project may
  take a dependency; Numerixx has none, so it writes any strong types by hand.
- Guide rules A14 and A15; also D15, replacements for standard facilities a toolchain lacks (behind an alias, chosen
  by a compile test, removed when no longer needed).

Decided 2026-12-13 on the guide's draft: a table for a user's type that is built on first use into a function-local
`static const` counts as constant data, not mutable state, so decisions 6 and 8 agree (guide D6, F12); each DLL gets
its own copy.

Follow-ups outside the guide: for Numerixx, done as D9 (`.planning/decisions/2026-12-13.md`: Numerixx keeps its
stricter rule, and the working files now state it as the headers do) and a backlog item in ROADMAP.md (bad arguments
reported as `non_finite`). The user's global rules on errors (with 3 and 4) and the two-uses line (with 7) were
brought in line on 2026-12-13, with the user's approval; they point to the guide's Part B.

### Outdated items

| Item | Superseded by | Why |
|---|---|---|
| EC++ Item 6, private undefined copy members (p37) | C++11 `= delete` (EMC++ Item 11 p74) | language feature |
| EC++ Item 20 by reference to const (p86) | C++11 move semantics (EMC++ Item 41) | qualified, see above |
| EC++ Items 54-55 TR1 and Boost (p263, p269) | C++11 standard library | TR1 absorbed |
| EC++ Items 47-48 traits and TMP (p226-233) | C++17 `if constexpr`, C++20 concepts | simpler means |
| EC++ Item 35 `tr1::function` (p169) | `std::function`, lambdas | names only |
| MEC++ Item 14 exception specifications (B72) | C++11 `noexcept`; dynamic specs removed in C++17 | removed |
| MEC++ Item 28 and appendix, `auto_ptr` (B159, B291) | C++11 `unique_ptr`; `auto_ptr` removed in C++17 | removed |
| MEC++ Item 29 reference counting by hand (B183) | `shared_ptr` (EMC++ Item 19) | library |
| ESTL Item 8 containers of `auto_ptr` (C40) | `unique_ptr` | removed |
| ESTL Item 41 `ptr_fun`, `mem_fun` (C173) | lambdas, `std::mem_fn`; adaptors removed in C++17 | removed |
| ESTL Item 46 function objects over functions (C201) | lambdas (C++11) | still right, older means |
| Sutter 75 avoid exception specifications (p146) | C++17 removal | moot |
| EMC++ Item 15 constexpr rules (p97) | C++14 relaxed, C++20 more (Josuttis C++20 Ch18) | rules changed |
| EMC++ Item 34 bind may help in C++11 (p240) | C++14 init capture | note obsolete |
| MC++D typelists Ch3 (p49) | C++11 variadic templates | language feature |
| CRTP for static interfaces (Iglberger G26 p225; Pikus Ch8) | C++20 concepts; C++23 deducing `this` | see below |
| SFINAE (Pikus Ch7 p121) | C++20 concepts (Turner p64-67) | simpler means |
| Tour of C++ 1st: concepts as future (p62) | C++20 concepts | later editions |
| Cukic's hand-rolled `expected` (p186) and range-v3 (Ch7) | C++23 `std::expected`, C++20/23 ranges | standardised |
| Reddy 1st ed. (2011) | Reddy 2nd ed. (2024) | new edition in library |
| Lakos 1996 | Lakos Vol. I (2020) | new edition in library |

Iglberger discusses CRTP against concepts himself (G26, "Future of CRTP"); deducing `this` is in Josuttis
C++23 Ch6 p49.

## 5. Gaps

The works to acquire, with identifiers and status, are kept in one list: `CPP-DESIGN-ZOTERO-ADDITIONS.md`.

- a, b, h. The origin of value-based polymorphism, "no raw loops" and "no raw synchronisation": Sean Parent,
  "Inheritance Is the Base Class of Evil", "C++ Seasoning", the "Better Code" talks.
- a. The formal paper on regular types, which EoP cites (p7, note 1): Dehnert and Stepanov, "Fundamentals of
  Generic Programming" (2000).
- d. Deterministic error values and the split between exceptions and error codes: Sutter, P0709 "Zero-overhead
  deterministic exceptions"; Wlaschin, "Railway Oriented Programming".
- d. C++26 contracts: P2900 "Contracts for C++"; the contracts papers by Lakos and colleagues.
- d. Exception safety, exception neutrality (decision 3) and the interface principle at length: Sutter,
  Exceptional C++, More Exceptional C++, Exceptional C++ Style.
- e, g. Current Stroustrup: A Tour of C++, 3rd ed. (C++20).
- i. Simplicity and deep modules: Ousterhout, A Philosophy of Software Design.
- i, k. Information hiding at its source: Parnas, "On the criteria to be used in decomposing systems into modules"
  (1972).
- k. Header-only library design, standard-library naming, API evolution: the Boost library requirements and
  guidelines; Winters, Manshreck and Wright, Software Engineering at Google (Hyrum's law); Abseil "Tip of the Week".
- k. Physical design beyond Vol. I: Lakos, Large-Scale C++ Vol. II.
- g. Generic programming in STL terms: Austern, Generic Programming and the STL.
- all. The source text: the C++ Core Guidelines themselves (isocpp), as a dated snapshot.
- e, h. Recent practice books: Bancila, Modern C++ Programming Cookbook; Andrist and Sehr, C++ High Performance.

## 6. Picking this up later

Next step: research briefs that turn the topic map into rules, each rule with one to three citations and any
dissent named, then the guide. Suggested grouping, one brief each:

1. Values and types (a, f): regular types, ownership, parameters and returns, aggregates, `<=>`.
2. Polymorphism and patterns (b, c, j): static dispatch, variant, type erasure, CRTP and deducing `this`, which
   GoF patterns survive in value form.
3. Errors and contracts (d, k-boundary): `expected` and its composition, assert, boundary validation, foreign
   boundaries, `[[nodiscard]]`. It starts from decisions 3 and 4 (Section 4) and adds Buonanno (DKUPTY47,
   Ch8 and 14.2) to the core books.
4. Generic and compile-time programming (e, g): concepts as the interface, constexpr cost and benefit in headers.
5. Algorithms and composition (h): named algorithms, ranges and `operator|` pipelines, tasks.
6. Design principles and API (i, k, l): SOLID applied functionally, YAGNI, physical design, header-only, ABI,
   testability.

Core books: Iglberger (47ZM2268); Beautiful C++ (EAYT2EKJ) with Grimm (JWVXD5TM); Effective C++ 3rd and Effective
Modern C++ (2QFA2WW7, 5I6XNR8A); Sutter and Alexandrescu (RFQVWBNQ); Elements of Programming (GHI66CNC); Cukic
(37U6CFXG); Reddy 2nd (5SJ3WVIB); Josuttis C++20 and C++23 (IIIWMAWP, 57JDMP87); Lakos Vol. I and EMC++S
(THEZ5SYQ, UZJS4DY4). Supporting: Turner, Pikus HoDP, C++ Templates 2nd, Meyer 1992, Larman 2001.

Size: six standard-depth briefs, each reading roughly 40-80 pages of the core books; the guide itself about 25-40
pages, or 60-100 numbered rules. Acquiring Sean Parent's talks (transcripts or slides), Exceptional C++ and P0709
first would close the two largest gaps (b/h origins and exception neutrality).

The user decided the disagreements on 2026-12-13 (Section 4, Decisions); every brief starts from them. The briefs
are in `.planning/research/cpp-guide/` (git-ignored, local); their acquisitions are merged into
`CPP-DESIGN-ZOTERO-ADDITIONS.md`. Done: 3, errors and contracts (2026-12-13; decisions 3 and 4 refined); 1, values
and types (2026-12-13; decision 5 settled, four conventions refined); 2, polymorphism and patterns (2026-12-13;
decisions 1 and 2 refined, challenge to decision 1 rejected); 4, generic and compile-time (2026-12-13; decision 6
settled, warnings-as-errors refined); 5, algorithms and composition (2026-12-13; numerical iteration rule,
four conventions refined); 6, principles and API (2026-12-13; pipe adaptors, header approval, header layout,
shared core). All six briefs are done, and a quick one on strong types (2026-12-13). The guide is written
(`~/.claude/skills/cpp-design/`: a rule index in `SKILL.md` and a file per part; 101 rules), its pipe rules settled
by a spike (`CPP-PIPE-ADAPTOR-SPIKE.md`), its fidelity to these decisions checked by Codex (18 findings, all fixed),
and read by the user (2026-12-13). The plan is complete.
