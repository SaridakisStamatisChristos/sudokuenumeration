# Sudoku Enumeration — Elite

[![Qualification](https://github.com/SaridakisStamatisChristos/sudokuenumeration/actions/workflows/qualification.yml/badge.svg)](https://github.com/SaridakisStamatisChristos/sudokuenumeration/actions/workflows/qualification.yml)
[![Release](https://img.shields.io/badge/release-v1.0.0-blue)](https://github.com/SaridakisStamatisChristos/sudokuenumeration/releases/tag/v1.0.0)

**Exact enumeration from first principles, in 160 lines of C++20.** Computes every completed 9×9 Sudoku grid count and the number of equivalence classes under digit relabelling, band/stack permutations, within-band/stack permutations and transpose. All partition tables, symmetry classes and fixed-point counts are generated at runtime. CPU-only; no external data, third-party libraries or floating-point counting.

```text
total=6670903752021072936960
essentially_different=5472730538
```

**Best measured default runtime: 2.10 seconds on GitHub CI** (Intel Xeon); 2.40 seconds locally (AMD EPYC). Both are below the challenge's five-second Elite threshold. Official consumer-CPU grading is separate.

## 1. Build and reproduce

```sh
g++ -O3 -std=c++20 -march=native -pthread sudoku.cpp -o sudoku
./sudoku --size 4
./sudoku --crosscheck 5
./sudoku --checkpoints
./sudoku
```

Requires a C++20 compiler supporting unsigned 128-bit integers (tested GCC 14.2 and 15.2). Default stdout contains exactly the two result lines; diagnostics and stage timings go to stderr. Tests return nonzero on detected mismatches. No input files or network access are used by the executable.

## 2. Exact method and why the reductions work

**Band enumeration.** Represent each stack's column digit sets as an unordered partition into three triples, encoded by bitmasks. Normalize the first stack by relabelling and generate the action of its stabilizer and stack swaps on the remaining partition pairs. Graph traversal yields 44 classes with computed frequencies. These operations preserve completion counts. Each band is a cubic bipartite digit/column graph: enumerate the first row as a perfect matching; its complement is a union of even cycles, with two alternating colourings per component for the other rows.

**Completion counting.** Enumerate middle-band column triples disjoint from the top triples. The bottom triples are their forced complements. The middle and bottom row realizations are independent once their sets are fixed, so multiply their colouring counts and sum. Weight each top class by its frequency and top-row realizations. Restore column order in the remaining stacks by multiplying by (3!)², divide by (3!)³ to fix the top-left box, then multiply by 9! to restore digit labels.

**Burnside enumeration.** Digit-unlabelled grids are exact covers by digit placements, each meeting every row, column and box once. A spatial symmetry fixes a cover iff it permutes its placements. Generate placement orbits, reject internally overlapping orbits and compress their unions into cell-orbit masks, retaining multiplicities. Exact-cover recursion counts these unions. Spatial conjugacy classes are generated from the wreath-product row/column group; transpose classes use the conjugacy type of the product. Sum fixed counts weighted by class size and divide by the spatial group order. The identity term comes from the independently computed total.

**Elite acceleration.** At the root of each fixed-point search, choose the cell orbit with fewest candidates. Generate commuting spatial transformations preserving that pivot. Their action partitions candidate unions into orbits with equal complementary cover counts. Evaluate one complement per orbit and multiply by the sum of its multiplicities. This preserves the exact count while eliminating redundant searches.

[Extended derivation, equations and implementation map →](docs/MATHEMATICAL_METHOD.md)

## 3. Qualification

Expected checkpoint stdout (all values computed):

```text
band_count=948109639680
band_count_fixed_box=2612736
band_classes=44
reduced_total=3546146300288
symmetry_group_order=3359232
total=6670903752021072936960
essentially_different=5472730538
```

The 4×4 test independently enumerates and canonicalizes all labelled grids, comparing its two orbits with the shared Burnside path. The seeded five-class test visits every explicit completion pair by column-wise backtracking without class weights, memoized counts or count multiplication. It visits 35,350,902,720 completions and checks 5,000 actual band symmetry transformations. CI verifies exact output, source restrictions and test completion.

## 4. Measured performance

| Measurement | Local | GitHub CI (post-merge) |
|---|---:|---:|
| Default run 1 | 2.49 s | 2.12 s |
| Default run 2 | 2.60 s | 2.10 s |
| Default run 3 | **2.40 s** | 2.11 s |
| Checkpoints | 2.52 s | 2.14 s |
| Five-class crosscheck | 21.30 s | 35.59 s |
| CPU | AMD EPYC 9V74 | Intel Xeon 6975P-C |
| GCC | 14.2.0 | 15.2.0 |

Local host: four-CPU quota. Burnside uses up to four workers; the crosscheck uses one per sampled class. No GPU. Local stage timings: partition setup 8 ms; completion counting 12 ms; Burnside 2,503 ms. Compared with the 32.40-second local baseline, the best local run is 13.5× faster. These are server measurements, not an official challenge score.

## 5. Submission and evidence

[Versioned v1.0.0 submission](https://github.com/SaridakisStamatisChristos/sudokuenumeration/releases/tag/v1.0.0) · [Single source](sudoku.cpp) · [Raw local outputs](evidence/elite-stdout.txt) · [Green release qualification](https://github.com/SaridakisStamatisChristos/sudokuenumeration/actions/runs/49629640899) · [Green post-merge qualification](https://github.com/SaridakisStamatisChristos/sudokuenumeration/actions/runs/49630949368)

Source Git blob: `2224406f3c366c3429a77f19f09d852881e32a49`. Baseline preserved at `v0.1.0`. Documentation on main may evolve independently of the frozen release; the enumerator is unchanged.

**References:** Felgenhauer & Jarvis, *Mathematics of Sudoku I* (2005); Russell & Jarvis, *Mathematics of Sudoku II* (2006). [Historical resources](https://www.afjarvis.org.uk/sudoku/).
