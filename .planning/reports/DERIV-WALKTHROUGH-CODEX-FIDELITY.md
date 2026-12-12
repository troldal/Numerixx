# Codex fidelity check, deriv walkthrough Parts I and II

Date: 2026-12-12  
Diff range: `f8f3523..71324cb`  
Lines below refer to the new side of `docs/deriv/WALKTHROUGH.md`.

1. **fid-1 - line 46 - note**

   Old: "for the Ridders methods an estimate of its error"  
   New: "for the three Ridders methods also an estimate of its error"

   Adds the number three. Harmless: `extrapolation` names exactly `Ridders`, `ForwardRidders` and `BackwardRidders` (`deriv.hpp:373-374`), and dispatch preserves their error estimates (`1628-1638`).

   Proposed text: "for the Ridders methods also an estimate of its error".

2. **fid-2 - line 52 - note**

   Old: "`order` (`first` to `fourth`)"  
   New: "`order`, whose values `first` to `fourth` name the orders 1 to 4"

   Adds the numeric mapping to this claim. Harmless: the enumerators explicitly equal 1, 2, 3 and 4 (`deriv.hpp:104-109`).

   Proposed text: "`order` (`first` to `fourth`)".

3. **fid-3 - line 69 - note**

   Old: "Its families are `Central<P>` ... `Forward<P>` ... and `Backward<P>`"  
   New: "There are three families of stencils"

   Adds an explicit count. Harmless: `is_stencil` recognises these three families (`deriv.hpp:344-357`).

   Proposed text: "Its families are `Central<P>`, `Forward<P>` and `Backward<P>`", retaining the existing descriptions of their points.

4. **fid-4 - lines 88-89 - minor**

   Old: "the change of an entry from its parent estimates its error"  
   New: "the change of an entry from its parent can serve as an estimate of the entry's error"

   Adds the hedge "can serve", weakening an account of what the implementation does into a statement of possibility. The implementation actually computes this change and uses it in the error estimate (`deriv.hpp:1521-1534`).

   Proposed text: "the change of an entry from its parent estimates the entry's error".

5. **fid-5 - line 92 - major**

   Old: "when the result looks untrusted (a pole close to x)"  
   New: "when the result looks untrusted, as it does when a pole lies close to x"

   Turns the parenthetical example into an assertion that a nearby pole makes the result look untrusted. That is misleading: the test examines the error estimate, value and floor, not the presence of a pole (`deriv.hpp:1565-1566`). The header explicitly documents nearby-pole cases that escape the flag (`309-312`).

   Proposed text: "when the result looks untrusted, for example because of a pole close to x".

6. **fid-6 - line 190 - major**

   Old: "`derivative` ... -> `derivative_default` ... -> `derivative_with_step` ... -> `stencil_derivative<Central<4>, 1>`"  
   New: "The call passes through four functions."

   Adds an exhaustive-sounding count. The listed functions are four stages of the main path, but the call also invokes `default_step`, `weighted_sum` and other helpers (`deriv.hpp:1705`, `1215-1217`). The new sentence therefore misstates the total.

   Proposed text: "The main call path passes through the following functions."

7. **fid-7 - line 242 - minor**

   Old: "Needs (checked at compile time): `method<M>`, `valid_order<N>`, `callable<F, T>`, `exact_weights<M, N, T>`."  
   New: "Four constraints are checked at compile time"

   Adds a count that can be read as exhaustive. Those four predicates appear in the requires-clause, but `real T` adds another constraint (`deriv.hpp:1746-1748`, `1778-1780`).

   Proposed text: "The requires-clause checks `method<M>`, `valid_order<N>`, `callable<F, T>` and `exact_weights<M, N, T>` at compile time."

8. **fid-8 - line 245 - note**

   Old: "Calls: `derivative_with_step` or `derivative_default`."  
   New: "`derivative_with_step` when you pass a step, and `derivative_default` when you do not."

   Adds the explicit condition selecting each callee. Harmless: the overload bodies implement exactly this mapping (`deriv.hpp:1753`, `1782`).

   Proposed text: "Calls: `derivative_with_step` or `derivative_default`."

9. **fid-9 - line 255 - note**

   Old: "for the one-sided Ridders methods max(|x|, 1) / 32"  
   New: "For the one-sided Ridders methods it returns max(|x|, 1) / 32 for every order."

   Adds the explicit order qualifier. Harmless: the one-sided branch uses `one_sided_divisor` independently of N (`deriv.hpp:1677-1678`).

   Proposed text: "For the one-sided Ridders methods it returns max(|x|, 1) / 32."

10. **fid-10 - line 281 - note**

    Old: "`exact_weights` is built from `holds_integers<T>(v)` ... and `largest_weight_integer<M, N>`"  
    New: "`exact_weights` is built from two pieces"

    Adds the explicit count two. Harmless: its definition applies `holds_integers` to `largest_weight_integer` (`deriv.hpp:633-634`).

    Proposed text: "`exact_weights` is built from `holds_integers<T>(v)` ... and `largest_weight_integer<M, N>`", retaining their descriptions.

11. **fid-11 - line 284 - note**

    Old: "Both decide with integers"  
    New: "Both `holds_integers` and `coarse` decide with integers"

    Changes the referents of "Both": the old paragraph's subjects are the gates `exact_weights` and `noisy`; the new sentence names their helpers. Harmless: both helpers use integer arithmetic (`deriv.hpp:161-188`), and the gates delegate to them (`634`, `217`).

    Proposed text: "Both gates decide with integers, because `epsilon()` need not be `constexpr` for a user's type."

12. **fid-12 - line 288 - note**

    Old: "`Forward<1>` for the one-sided Ridders methods"  
    New: "`Forward<1>` for the two one-sided Ridders methods"

    Adds the number two. Harmless: these are `ForwardRidders` and `BackwardRidders`, and both map to `Forward<1>` (`deriv.hpp:373-394`).

    Proposed text: "`Forward<1>` for the one-sided Ridders methods".

13. **fid-13 - lines 333-334 - minor**

    Old: "A finished tableau's result is untrusted when its estimate is at least a quarter of the value and far above its floor"  
    New: "When a finished tableau's estimate is at least a quarter of its value and far above its floor, the result is untrusted"

    Removes "result" as the established antecedent before introducing "its value" and "its floor". These can now appear to belong to the tableau or its estimate. The implementation compares `abs_error` against `abs(best) / 4` and `best_floor` (`deriv.hpp:1565`).

    Proposed text: "A finished tableau's result is untrusted when its error estimate is at least a quarter of the value and far above its floor."

14. **fid-14 - line 337 - note**

    Old: "`abs_error` = max(its change from its parent, its floor, its distance to the latest diagonal entry)"  
    New: "an `abs_error` that is the largest of three quantities"

    Adds an explicit count. Harmless: the implementation first combines change and floor, then includes disagreement with the latest diagonal entry (`deriv.hpp:1530`, `1555-1556`).

    Proposed text: "`abs_error` equal to the maximum of its change from its parent, its floor, and its distance to the latest diagonal entry."

15. **fid-15 - line 352 - note**

    Old: "(r f_new + f_old) / (r - 1), saturated"  
    New: "(r f_new + f_old) / (r - 1), saturated at every step"

    Adds the scope of saturation. Harmless: the multiplication and addition saturate separately, and a saturated sum remains at the maximum instead of being divided back down (`deriv.hpp:1382-1385`). The header's contract expressly says "saturated at every step" (`1367-1368`).

    Proposed text: "(r f_new + f_old) / (r - 1), saturated."

16. **fid-16 - lines 431-432 - note**

    Old: "A run-time check after the arithmetic would come too late."  
    New: "A check after the arithmetic would come too late"

    Drops the run-time qualifier, widening the statement to checks in constant evaluation as well. Harmless in this context: the guards are inside `constexpr` functions and precede the arithmetic in either evaluation mode; see `fits` and its use (`deriv.hpp:652-655`, `1173`).

    Proposed text: "A run-time check after the arithmetic would come too late."

17. **fid-17 - line 453 - minor**

    Old: "an intermediate that overflowed or underflowed (`divide_by_powers`)"  
    New: "an intermediate value that overflowed or underflowed; `divide_by_powers` exists for the last of these"

    Narrows the helper's association to the last listed outcome, zero or underflow. The old reference covered both intermediate overflow and underflow. The helper's contract explicitly covers both (`deriv.hpp:804-816`).

    Proposed text: "an intermediate value that overflowed or underflowed (`divide_by_powers`)."

18. **fid-18 - line 483 - major**

    Old: "written that way so that a NaN h fails it too"  
    New: "fails it as well, since every comparison with a NaN is false"

    Adds a false reason. `!=` is true for a NaN, including comparison with itself; `math.hpp:122` explicitly states this. The particular comparison `h > T(0)` is false, which is sufficient for the guard (`deriv.hpp:1627`).

    Proposed text: "fails it as well, since `h > T(0)` is false for a NaN."

19. **fid-19 - line 490 - minor**

    Old: "they are built once, at compile time, without knowing `T`"  
    New: "the tables can be built once, at compile time, without knowing `T`"

    Replaces actual construction with capability. The tables are constructed during constant evaluation: `make_table` is `consteval`, and the engines initialise `constexpr` tables from it (`deriv.hpp:521-522`, `1169`, `1426`).

    Proposed text: "the tables are built once, at compile time, without knowing `T`".

20. **fid-20 - line 493 - note**

    Old: "The overload is removed, and the call does not compile."  
    New: "The overload is removed, and no other overload matches the call."

    Adds an assertion about the remaining overload candidates. Harmless: all four public `derivative` overloads require `exact_weights`, so changing to a deprecated twin cannot rescue this call (`deriv.hpp:1746-1748`, `1778-1780`, `1801-1803`, `1822-1824`).

    Proposed text: "The overload is removed, and the call does not compile."

21. **fid-21 - line 494 - note**

    Old: "`largest_node` is K, the farthest node"  
    New: "`largest_node` returns K, the node farthest from 0"

    Adds the explicit reference point 0. Harmless: `largest_node` returns the largest absolute node magnitude (`deriv.hpp:1126-1133`).

    Proposed text: "`largest_node` returns K, the farthest node."

22. **fid-22 - lines 498-499 - note**

    Old: "`propagated_floor` of the parents' floors"  
    New: "`propagated_floor` of the floors of the two parents"

    Adds the explicit count two. Harmless: the call uses the current-row parent and previous-row parent (`deriv.hpp:1501`).

    Proposed text: "`propagated_floor` of the parents' floors".

23. **fid-23 - lines 513-514 - minor**

    Old: "notes marked **C++ note** explain a language feature where the code uses one that isn't everyday C++"  
    New: "Notes marked **C++ note** explain a language feature wherever the code uses one that is not everyday C++."

    "Wherever" broadens the statement into a promise of coverage at every such occurrence. The old wording describes the notes without that explicit universal scope. The header cannot establish the walkthrough's annotation coverage.

    Proposed text: "Notes marked **C++ note** explain a language feature where the code uses one that is not everyday C++."

24. **fid-24 - lines 516-518 - note**

    Old: "The tables that show the inside of Ridders' method, which the library doesn't expose, come from the Python prototype"  
    New: "The library does not expose the inside of Ridders' method, so the tables that show it come from the Python prototype"

    Adds an explicit causal connection between non-exposure and use of the prototype. The header supports the non-exposure premise: tableau rows are local variables, and the function returns an `Estimate` (`deriv.hpp:1449-1453`, `1557-1566`). It cannot independently establish why that particular prototype was chosen.

    Proposed text: "The tables that show the inside of Ridders' method, which the library does not expose, come from the Python prototype."

Hunks read: 9 of 9, including both sides and surrounding context.  
Verdict: The pass is not wording-only; it adds false or misleading claims and changes several qualifiers and scopes.