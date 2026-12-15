# Sudoku enumeration
C++20, one translation unit, no input files or dependencies. All partitions, representatives, completion counts and fixed-point counts are generated at runtime. No GPU is required.

## Build and run
```sh
g++ -O3 -std=c++20 -march=native -pthread sudoku.cpp -o sudoku
./sudoku --size 4
./sudoku --crosscheck 5
./sudoku --checkpoints
./sudoku
```
Tested compiler: GCC 14.2.0 (Debian). The local execution environment reports AMD EPYC 9V74, a four-CPU cgroup quota; this is a shared server, not a consumer CPU benchmark. The program uses at most four workers for Burnside, with no distributed execution. The crosscheck runs independent sampled classes in parallel.

## Derivation
**Band enumeration.** Represent the column digit sets of each box as an unordered partition of the nine digits into three triples. Generate all partitions directly. Normalize the first partition to three consecutive triples by relabelling. Generate the action of its stabilizer (within-triple digit swaps and triple permutations) and swaps of the three stacks, renormalizing after changing the first stack. Breadth-first traversal of this finite action partitions all ordered pairs of remaining partitions into classes; class frequency is the number of such pairs reached. Column permutations within each stack and relabelling preserve completion counts. A band has one edge for each digit in each column, forming a cubic bipartite graph. Its three rows are labelled perfect matchings. Enumerate the first matching; the residual degree-two graph is a union of even cycles, each with two ways to assign the other two rows. Their product counts the band realizations exactly.

**Completion count.** For every top partition triple, enumerate ordered middle-column triples disjoint from the top column sets, independently in each stack. Each bottom column set is the complement of the top and middle sets. Since the top and middle boxes each contain each digit once, the bottom box does too. Multiply the middle and bottom row-colouring counts and sum. Multiply by top-band row realizations and class frequencies. The remaining two stacks have (3!)² column orderings; for the normalized first stack there are (3!)³ digit relabellings within its columns, exactly one of which fixes the top-left box in reading order. Thus multiply the accumulated sum by (3!)²/(3!)³ and then by 9! for the total. The same factor without completion counts produces the band count.

**Burnside.** An unlabelled grid is a partition of the cells into nine digit placements; each placement hits every row, column and box once. Generate placements by exhaustive row-wise search. A spatial permutation fixes an unlabelled grid iff it permutes its digit placements, so the grid is a union of entire placement orbits. Reject overlapping orbits and count exact covers by the remaining orbit unions, retaining multiplicities for distinct placement orbits with the same union. Compress cell orbits into bits; choosing one uncovered cell orbit and trying each compatible placement orbit gives a unique recursion for each cover. Memoization changes no counts. The row permutation group W is a wreath product; classes are determined by the multiset of block-cycle lengths and internal permutation cycle types. Generate W and its class frequencies. Nontranspose spatial classes are unordered pairs of W classes, weighted by their product (twice for different classes); transpose classes are represented by (p, identity) followed by transpose, weighted by |W| times the class size of p, since their invariant is the conjugacy class of the product. Sum fixed-grid counts weighted by these frequencies, divide by the spatial group order. The identity term is the total divided by 9!, as digit relabelling acts freely. The 4×4 case uses the same fixed-grid exact-cover and Burnside functions, with independent canonicalization of every labelled small grid.

**Independent checks.** Seeded selection picks band representatives. The slow backtracker assigns every legal middle-column row permutation, then every legal lower-column row permutation in the first two stacks; the last stack is uniquely forced by row and column constraints and is validated. It uses no class frequencies, cached completion counts or symmetry division. A thousand seeded transformations per sampled band also apply actual row, column and digit permutations and reclassify the result. Any mismatch fails.

Background: B. Felgenhauer and F. Jarvis, *Mathematics of Sudoku I*; E. Russell and F. Jarvis, *Mathematics of Sudoku II*. https://www.afjarvis.org.uk/sudoku/ . The placement-orbit exact-cover implementation and partition graph computation are generated directly from constraints, not imported tables.

## Qualification status
Both 9×9 counts and every checkpoint have matched in local execution; the 4×4 Burnside count agrees with independent orbit canonicalization. Five-class exhaustive crosscheck and isolated timings are required before claiming a graded pass. CI records raw outputs. No consumer-hardware score is claimed.
