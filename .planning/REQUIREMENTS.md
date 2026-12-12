# Requirements: Numerixx

**Defined:** 2026-12-12
**Core Value:** Correct numerical results with honest error estimates, on any real type, from algorithms traced to
published mathematics.

## v2.0 Requirements

Requirements for the first release of Numerixx 2. Each maps to a roadmap phase. A code phase adds its own here when
it is discussed; its API is specified in `docs/<module>/PHASE<n>_API.md`.

### Documentation

- [ ] **DOC-01**: A reader learns `nxx::roots` from its manual chapter alone: every page does its job within its
  budget, every number on a page comes from a program run as a test, and the chapter passed its review round
- [ ] **DOC-02**: The same for `nxx::quadrature`'s chapter

### Book

- [ ] **BOOK-01**: The deriv book builds as the general book *Numerical Methods with Numerixx*, deriv as its first
  part, with no API reference left in it

### Release

- [ ] **REL-01**: Numerixx 2.0 is released, with the manual hosted and versioned as the user decides

## Later Requirements

Deferred to a later release: the backlog in `.planning/ROADMAP.md`.

## Out of Scope

| Feature | Reason |
|---------|--------|
| A linear algebra library | Dense kernels stay internal; the API takes `std::span` / `std::mdspan` |
| Code from GPL, LGPL, AGPL, Numerical Recipes or unlicensed sources | Licensing: code only from Numerixx 1.x and Boost.Math |

## Traceability

| Requirement | Phase | Status |
|-------------|-------|--------|
| DOC-01 | Phase 10 | In progress |
| DOC-02 | Phase 11 | Pending |
| BOOK-01 | Phase 12 | Pending |
| REL-01 | Phase 13 | Pending |

**Coverage:**
- v2.0 requirements: 4 total
- Mapped to phases: 4
- Unmapped: 0

---
*Requirements defined: 2026-12-12*
*Last updated: 2026-12-12 after the move to GSD*
