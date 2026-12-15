# Mathematical and implementation notes

These notes supplement the short challenge README. The enumeration is implemented entirely in [sudoku.cpp](../sudoku.cpp); the published program does not read these notes, the reference answers, or any verification artifacts.

## 1. Objects and equivalence

A labelled Sudoku grid is a function from the 81 cells to nine distinct digits, with each digit occurring exactly once in every row, column and box. Digit relabelling acts freely: a permutation fixing a complete labelled grid must fix every digit, since every digit occurs. Quotienting by this action therefore divides the labelled count by 9!.

For a box width b, the spatial row group W consists of a permutation of the b bands and independently a permutation of the b rows within each band. Consequently |W| = (b!)^(b+1). The column group is another copy. Transposition exchanges the two factors, giving G = (W × W) ⋊ C₂ of order 2|W|². The action on unlabelled grids implements exactly the equivalence relation in the challenge. The same group construction works with b=2 and b=3.

## 2. Band enumeration as partitions

A band consists of three adjacent rows. In each stack its three column digit sets form a partition of the nine digits into three disjoint triples. Forget their column order temporarily, represent each triple by a nine-bit mask, and sort the masks numerically. There are 9! / ((3!)³ × 3!) possible unordered partitions; the program generates them by checking masks for cardinality and disjointness, not by inserting that count.

Normalize the first stack to the partition B into consecutive digit triples by a deterministic relabelling. Enumerate ordered pairs (A,C) of remaining partitions. The following actions preserve both the number of row realizations and the number of full-grid completions:

* Swap two digits in one triple of B.
* Exchange two triples of B.
* Swap the second and third stacks.
* Swap the first and second stacks, then normalize the new first stack.

The first two types generate the stabilizer of B. The last two generate stack permutations on the normalized quotient. Column permutations within each stack were already absorbed by sorting the triples. A graph traversal using these actions assigns a representative and frequency to each pair. The resulting 44 classes are classes of column-set patterns, not necessarily orbits of fully row-labelled bands under the spatial band group alone.

### Row realizations

Construct a bipartite graph with nine column vertices and nine digit vertices, joining a column to the three digits in its set. Every column and every digit has degree three. A valid row is a perfect matching; a complete band is an ordered decomposition into three perfect matchings. Enumerate every first matching using a used-digit mask. Removing its edges leaves a 2-regular bipartite graph, hence disjoint even cycles. Each component has exactly two alternating assignments to rows two and three. If k(M) is the number of components after removing first matching M, the band weight is

    R(B,A,C) = sum over M of 2^k(M).

This explains the connected-component traversal in Bands::colourings. Row realizations are computed once for each generated representative and propagated only through proven count-preserving actions.

## 3. Exact total via compatible column sets

Fix one ordered top-band column-set pattern. Enumerate middle-band partitions and all orders of their triples in each stack. Reject choices intersecting the top column set. The bottom set in a column is then the complement of the union of the top and middle sets.

The three bottom sets in any stack partition all digits: each digit occurs in exactly one top column and one different middle column in the stack, so it is absent from exactly the third column. Every valid middle and bottom row realization can be combined independently once those column sets are fixed; the row, column and box constraints are then all satisfied. This is a bijection, not a heuristic.

Let C_i be the completion count for one top pattern, R_i its number of top-band row realizations, and f_i the number of normalized partition pairs in its class. The program evaluates

    S = sum_i f_i R_i C_i
    Q = sum_i f_i R_i

using generated compatible partitions and runtime-generated row weights. The first stack has fixed ordered column sets. Restoring the order of the other two stacks multiplies by (3!)². Among the resulting labelled grids, the (3!)³ permutations within the first stack's three digit triples act freely on its top-left box arrangements; exactly one arrangement fixes that box to the prescribed reading order. Thus

    fixed-box band count = Q × (3!)² / (3!)³
    fixed-box grid count = S × (3!)² / (3!)³
    total grid count     = fixed-box grid count × 9!

The reduced_total checkpoint is a further specified arithmetic quotient of the computed total, not a separately enumerated quantity. The implementation uses 128-bit accumulators for the total, Burnside numerator and decimal conversion.

## 4. Burnside without enumerating digit permutations

Represent each digit by its placement: an 81-bit set meeting every row, column and box exactly once. A digit-unlabelled grid is an unordered exact cover of the cells by these placements. placements(b) generates them by row recursion with column and box masks.

Given a spatial permutation g, an unlabelled grid is fixed precisely when g permutes its placements. Such a cover is a union of complete orbits of the placement action. An orbit containing two intersecting placements can never occur in a cover. For every other orbit, its union is invariant under g and is therefore a union of whole cell orbits. Compress those cell orbits into bit positions.

Several distinct placement orbits can have the same union. Keep their multiplicity w(A) for each union mask A. For remaining cell-orbit mask L, choose an uncovered bit p and use

    F(0) = 1
    F(L) = sum over A ⊆ L containing p of w(A) F(L \ A).

Every exact cover has precisely one member covering p. Recursing on its complement neither loses nor duplicates covers. Multiplicity records the number of distinct ways to choose the orbit represented by a union. Cover::count chooses a bit with few eligible candidates and memoizes subproblems by L; a cache capacity limit affects performance only.

### Spatial conjugacy compression

Conjugate permutations have equal fixed-grid counts. For a wreath-product row permutation, follow each band cycle and compose its induced within-band permutations. The multiset of pairs (band-cycle length, cycle type of the internal product) characterizes conjugacy. The code enumerates W itself and computes the class frequencies from those keys.

For nontransposed elements of G, use one unordered pair of W classes, since transposition exchanges row and column factors. If the class sizes are a and c, the weight is ac for equal classes and 2ac otherwise. For transposed elements, conjugacy is determined by the W class of the product of the two permutations; a representative is (p, identity) followed by transpose. For every product in that class and every choice of one factor there is exactly one other factor, so its weight is |W| times the class size.

The identity fixed count is obtained from the independently computed total divided by 9! (for 9×9). For 4×4 it is computed through the exact-cover routine itself. The weighted sum of fixed counts is divided by |G|. The code verifies the weight sum equals |G| and the Burnside numerator is divisible by it.

## 5. Elite optimization: centralizer root orbits

Let H be the subgroup generated by tested spatial transformations h satisfying hg=gh and preserving the chosen pivot cell orbit. The implementation tests row-only, column-only and simultaneous equal row/column permutations; it does not need to generate the full centralizer.

Each h sends a g-placement orbit to another g-placement orbit, preserves disjointness, and maps cell-orbit masks bijectively. It therefore maps candidate unions containing the pivot to candidate unions containing the pivot. For any candidates A and B in the same H orbit, h induces a bijection between exact covers of the complement of A and exact covers of the complement of B. Hence F(full \ A) = F(full \ B).

Traverse each candidate orbit O using the tested generators and replace its root contribution by

    (sum_{A in O} w(A)) × F(full \ representative(O)).

This is exact even when several distinct placement orbits have identical cell unions. Neither uniform orbit sizes nor a free H action is assumed. The generators, masks, weights and orbit representatives are all constructed anew on each execution. No symmetry fixed-point counts are stored in the source.

## 6. Implementation map and verification boundaries

| Symbol | Role |
|---|---|
| Bands::Bands | partitions, normalized action, class frequencies and compatible column sets |
| Bands::colourings | perfect-matching enumeration and cycle counting |
| Bands::completion | exact sum of middle/bottom row-weight products |
| Plain::columns / Plain::rows | independent enumeration of explicit completions |
| symmetry_check | reconstruct actual band, transform and reclassify |
| wreath / wreath_key / wreath_classes | generated spatial group and class weights |
| placements / fixed_grids | digit placements and compressed fixed-grid exact covers |
| Cover::count | exact-cover recursion and memoization |
| burnside | weighted fixed-point sum and divisibility check |
| small_grids / small_orbits | independent exhaustive labelled 4×4 enumeration and canonicalization |

The slow crosscheck does not reuse the fast completion table. For each chosen top pattern, it traverses legal middle column sets and enumerates actual row assignments for both remaining bands. It keeps the explicit lower-band assignment codes for a given column-set choice, then visits every upper/lower assignment pair individually, incrementing the count and an unsigned checksum. The checksum is a diagnostic, not a proof of uniqueness or a cryptographic digest. This is column-wise backtracking with constraint propagation, not a naive cell-by-cell search. It does not apply class weights or symmetry reductions to completion counts.

The symmetry test chooses a valid realization of each sampled pattern and uses seeded digit, column and within-band row permutations to check canonical-class invariance. Crosscheck sampling is reproducible with the tested standard-library implementation; C++ does not specify identical std::shuffle sequences across all library implementations. Parallel jobs are collected in deterministic index order. Burnside uses up to four workers; the crosscheck launches one worker per requested class.

The 4×4 test independently enumerates every labelled grid and canonicalizes under the full spatial group and digit relabelling, then compares this count with the shared Burnside routine. CI checks the exact required stdout and scans the source for forbidden checkpoint literals. The source uses GCC/Clang's unsigned 128-bit integer extension and standard-library facilities; there are no third-party runtime dependencies. The release was tested on server CPUs, not on the grader's consumer CPU. No formal machine-checked proof, official grading result, or novelty claim is asserted.

## References

* Bertram Felgenhauer and Frazer Jarvis, *Mathematics of Sudoku I* (2005).
* Ed Russell and Frazer Jarvis, *Mathematics of Sudoku II* (2006).
* [Frazer Jarvis's Sudoku enumeration resources](https://www.afjarvis.org.uk/sudoku/).

These works establish the historical enumeration problem and results; the implementation constructs its own partitions and fixed-point counts at runtime.
