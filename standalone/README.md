# LOP4P, stand-alone

The four-point pose solver of D. Lehavi and B. Osserman, "A polynomial formula for the perspective four
points problem", International Journal of Computer Vision 134, 133 (2026),
https://doi.org/10.1007/s11263-025-02660-8 (arXiv:2501.13058), as plain C++11 with no dependencies.
The same solver, in OpenCV's conventions, is in `../opencv-5.x-lop4p.diff`.

## Recommendation

1. With many samples at hand, call `solveScalesBatch`. Each SIMD lane then holds a different
   configuration, and this is the fastest layout.
2. With one sample at a time (a RANSAC loop that draws, solves and tests one sample per iteration, as in
   OpenCV's USAC), call `solveScales`. It fills four lanes with the four quadratics of the one
   configuration.

Time for the polynomial part (object points and rays in, depths and measure out), in nanoseconds per
configuration:

| | SSE2 (2 doubles per register) | AVX2 (4) | AVX-512 (8) |
|---|---|---|---|
| the library published with the paper (batches of 32) | 613 | 459 | 452 |
| `solveScales`: one configuration per call, four lanes | 256 | 207 | 210 |
| `solveScalesBatch`: one configuration per lane | 215 | 124 | 93 |
| `solveScalesBatch` with the shared graph (optional, see below) | 205 | 104 | 80 |

(One core of an Intel Xeon at 2.1 GHz, GCC 13, 200,000 random configurations, best of 9 repetitions;
`bench_lop4p.cpp`.)

On 64-bit ARM (NEON, two doubles per register; Apple M5 Pro, AppleClang 21, same program):
`solveScales` 82 ns, `solveScalesBatch` 66 ns (1.25 times faster), and 64 ns with `LOP4P_BATCH_PAIR`.

Against the library published with the paper, both functions are faster and give statistically the same
results. They also remove a stack overflow in that library (its table of intermediate values has 172
rows, and with GCC 13 the evaluation graph needs 173). No test showed them worse in any respect.

Against each other: the batch function is faster per configuration at every instruction set, and its
advantage grows with the register width. The one-at-a-time function is the right one only when the
caller cannot collect samples.

## Outline

| file | what it is |
|---|---|
| `lop4p.h` | the interface, with the meaning of every function and of the returned measure |
| `lop4p.cpp` | the solver |
| `lop4p_simd.h` | small vector types: AVX-512, AVX2, SSE2, NEON (64-bit ARM) and plain C++ |
| `lop4p_q0_coeffs.inl`, `lop4p_all_coeffs.inl` | generated code for the coefficients of the quadratics; do not edit |
| `gen_lop4p_coeffs.py` | generates the two files above from the paper's polynomials, with exact checks |
| `test_lop4p.cpp` | tests (no framework needed) |
| `bench_lop4p.cpp` | the timing above |
| `CMakeLists.txt` | builds the library, the tests and the timing program |

Build and test:

    cmake -S . -B build
    cmake --build build
    ctest --test-dir build        # or build/test_lop4p for the details
    build/bench_lop4p

Options: `-DLOP4P_NATIVE=OFF` compiles for the baseline instruction set instead of the build machine's;
`-DLOP4P_BATCH_SHARED_GRAPH=ON` selects the shared graph described below;
`-DLOP4P_BATCH_PAIR=ON` makes `solveScalesBatch` work on two registers at a time (it gained about 17%
with AVX-512, and little with SSE2, AVX2 or on an Apple M5 Pro, within the variation between runs);
`-DLOP4P_PAPER_LIBRARY_DIR=<dir>` adds the paper's library to the timing.
Without CMake: compile `lop4p.cpp` with your project, with `-ffp-contract=off` (see "Identical results").
The instruction set is fixed at compile time by the compiler's flags; there is no run-time dispatch.

Use:

    #include "lop4p.h"

    // one sample: image points in pixels, pinhole camera
    double R[3][3], t[3];
    double measure = lop4p::solvePose(objectPoints, imagePoints, fx, fy, cx, cy, R, t);
    if (measure <= 3 * inlierThreshold) { /* use R, t */ }

    // many samples: rays (x, y, 1) in normalized image coordinates
    lop4p::solveScalesBatch(objectPoints, rays, count, scales, measures);
    for (size_t k = 0; k < count; k++)
        if (measures[k] * lop4p::meanSquaredRayDistance(rays[k]) * focal <= 3 * inlierThreshold)
        {
            lop4p::refineScales(objectPoints[k], rays[k], scales[k]);
            lop4p::poseFromScales(objectPoints[k], rays[k], scales[k], R, t);
        }

## Details

### The two layouts

The method computes, for each of the four points, a quadratic whose root is the squared depth of the
point. The cost is in the coefficients: polynomials of degree 6 in 12 quantities, evaluated here
by generated straight-line code with shared subexpressions (303 operations for one quadratic).

* **One configuration per call** (`solveScales`). The four quadratics of the configuration go into
  four SIMD lanes, and one formula serves all four. Lanes 0 to 2 relabel points 0, 1, 2, which is how
  the paper defines Q1 and Q2 from Q0. Lane 3 puts point 0 on the optical axis and point 3 in its
  place, so the same formula gives the depth of point 3. Only the 303 operations run in the lanes;
  preparing the input, choosing among the 16 root combinations and converting to depths are plain C++.
* **Many configurations** (`solveScalesBatch`). Each lane holds a different configuration, so every
  step runs in the lanes, and relabeling the points is free (it only changes which register is passed
  as which variable). The formula is evaluated four times per register of configurations.

With 4-wide registers both layouts spend the same number of SIMD operations on the polynomials per
configuration (303). The batch layout wins because the rest of the work is vectorized too, and with
8-wide registers it also halves the polynomial work per configuration. That is the pattern in the
table above.

### An optional shared graph (`LOP4P_BATCH_SHARED_GRAPH`)

In the batch layout nothing forces the four quadratics to share one formula. `lop4p_all_coeffs.inl`
holds one evaluation graph for Q0, Q1, Q2 and the paper's own Q3, with subexpressions shared among all
twelve coefficients: 1004 operations, against 4 x 303 = 1212. (Q0, Q1 and Q2 together need 815; Q3
alone needs 249, fewer than the 303 of the relabeled Q0.) The last line of the timing table is
`solveScalesBatch` compiled with this option.

It is off by default because the results then differ from `solveScales`. The paper's Q3 and the formula
of lane 3 are different quadratics. For consistent data both have the true squared depth of point 3 as
a root (`gen_lop4p_coeffs.py` checks this exactly), and their other roots differ. Under noise they give
slightly different depths for point 3, and so a different measure for a given sample: per sample the
ratio of the two measures was between about 0.7 and 1.5 for 80% of the samples. Over many samples nothing
changes (`compare_graphs.cpp`; f = 800 px, noise 0.5 px, 20,000 correct and 20,000 wrong samples per
line; each pair is relabeled Q0 / paper's Q3):

| object, distance | median measure of correct samples | correct samples kept by the rule | wrong samples rejected | median depth error of kept samples |
|---|---|---|---|---|
| cube, 4 | 1.45 / 1.46 px | 81.3 / 81.2 % | 99.0 / 99.0 % | 0.94 / 0.94 % |
| cube, 16 | 1.10 / 1.08 px | 79.5 / 79.2 % | 99.6 / 99.6 % | 3.20 / 3.18 % |
| square, 4 | 1.04 / 1.04 px | 83.9 / 83.8 % | 98.3 / 98.4 % | 1.30 / 1.30 % |
| square, 16 | 0.80 / 0.80 px | 80.1 / 80.2 % | 99.4 / 99.4 % | 3.90 / 3.89 % |

("The rule": keep a sample when its measure in pixels is at most 3 times an inlier threshold of 3 sigma.)

### Identical results

`solveScalesBatch` does the same floating-point operations as `solveScales`, in the same order, so the
two return identical numbers. This holds when the compiler does not, on its own, fuse a multiplication
with an addition in one of them: compile `lop4p.cpp` with `-ffp-contract=off` (GCC, clang), as
`CMakeLists.txt` does. The test then requires all 20,003 of its samples to be identical, and they are,
with GCC 13 and clang 18, for AVX-512, AVX2, SSE2 and plain C++. Without the flag the two agree up to
rounding, which near-degenerate samples amplify; the test then checks the distribution of the
differences.

### The paper's library

The library published with the paper also puts different configurations in different lanes (32 at a
time). It is slower than `solveScalesBatch` for reasons that are not about the layout:

* it walks the evaluation graph through tables of indices, reading and writing every intermediate
  value in memory, where the generated code here keeps them in registers;
* it builds a separate graph for each coefficient (385 nodes for Q0 in the paper's count, 303 here with
  one shared table), and its graph for Q3 is separate as well;
* the preparation of the input and the roots are computed one configuration at a time;
* it computes the six residuals for each of the 16 root combinations (96), where each residual depends
  on only two of the four choices (24 distinct ones).

### The measure and accuracy

`solveScales` returns the method's consistency measure m. `solvePose` returns it scaled to pixels,
m * s^2 * f, where s^2 is the mean squared distance between the four unit rays. The file
`../opencv-5.x-lop4p.diff` adds `modules/geometry/misc/p4p/README.md`, which gives the distribution of
this value, the rejection rule used in RANSAC (reject above 3 times the inlier threshold) and the
accuracy measurements; they apply to this code as well, since it does the same computation
(`test_lop4p.cpp` reproduces the figures of the OpenCV tests).

One point to know when using a single solve on noisy data: the typical error is lower than that of a
three-point solver, and a grossly wrong pose is more frequent. Most of these poses are mirror images of
the object: the method chooses among root combinations by the mismatch of distances, and distances are
the same for an object and its mirror image. The measure identifies only part of these cases. The
numbers are in the README named above ("A single solve on four points"). In RANSAC such a pose costs
one evaluation and does not change the result.

### Generated code and its checks

`python3 gen_lop4p_coeffs.py lop4p_q0_coeffs.inl lop4p_all_coeffs.inl` rewrites the two generated
files. Before writing, the script checks, in exact rational arithmetic:

* each evaluation graph against its polynomials, at random points;
* the formulas against geometry: for random rational object points, poses and image points, the true
  squared depths are roots of Q0, Q1, Q2, of the paper's Q3, and of the formula used in lane 3.

### Not tested

Microsoft's compiler. The NEON code was tested on an Apple M5 Pro with AppleClang 21 (all tests pass,
including identical results from the two functions); other ARM machines and compilers were not tried.
Other machines get the plain C++ path, which is tested by defining `LOP4P_NO_SIMD`. The first line
printed by `test_lop4p` and `bench_lop4p` names the path that was compiled.

### License

The files carry an Apache-2.0 notice, the license of OpenCV 5, as a placeholder. Change it as you see
fit; nothing here is copied from OpenCV.
