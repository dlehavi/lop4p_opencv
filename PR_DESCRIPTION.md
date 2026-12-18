**Title:** geometry: four-point pose solver of Lehavi–Osserman (SOLVEPNP_LOP4P, solveLOP4P)

Discussed in #30950.

### Summary

Adds the perspective-four-point solver of D. Lehavi and B. Osserman, "A polynomial formula for the perspective four points problem", International Journal of Computer Vision 134, 133 (2026), https://doi.org/10.1007/s11263-025-02660-8 (arXiv:2501.13058).

The method finds the depths of the four points by explicit polynomial formulas, which reduces the problem to absolute orientation. The first part of the computation also gives a consistency measure, so RANSAC samples that contain a mismatched point can be rejected before their pose is computed.

New API (no existing public function or struct changes):

* `SOLVEPNP_LOP4P` for `solvePnP`, `solvePnPGeneric` (exactly 4 points, 0 or 1 solution) and `solvePnPRansac`. The name carries the authors' initials, as in `CALIB_HAND_EYE_TSAI`, since there are other four-point methods.
* `double solveLOP4P(objectPoints, imagePoints, cameraMatrix, distCoeffs, rvec, tvec, depths = noArray())`. It returns the consistency measure in pixels, or +infinity when no pose is found (two object points coincide, or all four lie on one line).

`solvePnPRansac(..., SOLVEPNP_LOP4P)` with more than 4 points runs USAC with a new minimal solver on samples of 4 points:

* a sample is rejected before its pose is computed when its measure is more than 3 times `reprojectionError` (about 0.2 µs, against about 4 µs for a pose);
* the search runs without local optimization, and the best pose is polished on its inliers at the end.

### Results

In short, against `solvePnPRansac` with `USAC_DEFAULT`: 6.4 times faster, with the same median and mean error and a slightly higher 95% error (2.98° against 2.79°). Under equal USAC settings LOP4P is about 1.6 times faster than P3P with the same errors, on each of four object shapes. As a single solve on four noisy points it is typically more accurate than P3P but more often grossly wrong (table 3).

How the numbers are stated:

* Rotation error: the angle between the estimated and the true rotation. Translation error: the distance between the estimated and the true translation, in percent of the true distance.
* Each is given as **median / mean / 95%**: half of the cases are below the median, 19 of 20 are below the 95% value. The mean is far above the median in every table, because a few percent of the poses are grossly wrong and dominate it.
* The statistics are over all cases of a table, none left out.
* Synthetic data; 5.x built with Eigen; one core of an Intel Core i7-8665U (1.9 GHz, AVX2). The same programs on an Intel Xeon (2.1 GHz, AVX-512) gave the same picture ("Machines" below).
* RANSAC scenes: 500 points on one of four shapes, each about 2 units across: in a cube, on a square, on two skew lines, on two planes meeting at an edge (angle 45° to 135°). Focal length 400 to 3200 px; object at a distance of 3 to 24; 30, 50 or 70 % wrong matches; noise σ of 0.5 or 2 px. `reprojectionError` is 3σ, or the default 8 px where stated.

The settings that are compared. A call of `solvePnPRansac` through USAC has up to three stages, and the tables differ in which of them run:

1. **Search**: draw a minimal sample (3 points and a fourth to choose among the solutions for P3P, 4 points for LOP4P), compute its pose, count the points that agree, keep the best. With LOP4P a sample whose measure is too large is dropped before its pose is computed.
2. **Local optimization** (optional): each time a better pose is found, solve again up to 10 times on random groups of 12 of its inliers with the non-minimal solver (DLS), and keep any improvement.
3. **Final polish** (optional): after the search, solve on all inliers of the best pose with the non-minimal solver (3 rounds).

* `USAC_DEFAULT` runs all three with P3P. This is what users get today, and it is the reference of table 1.
* `SOLVEPNP_LOP4P` runs stages 1 and 3 with the new solver. This is what the pull request adds.
* Table 2 runs both solvers under the same stages, to separate the effect of the solver from the effect of the stages.
* Stages 2 and 3 need OpenCV built with LAPACK or Eigen; without them they do nothing, for either solver ("Other checks").
* Table 3 is not RANSAC: one `solvePnP` call on exactly four points.

**Table 1. `solvePnPRansac`, the code as it is** (69,120 scenes per threshold, all four shapes)

| | `USAC_DEFAULT` (P3P), 3σ | `SOLVEPNP_LOP4P`, 3σ | `USAC_DEFAULT` (P3P), 8 px | `SOLVEPNP_LOP4P`, 8 px |
|---|---|---|---|---|
| time per call, ms: median / mean / 95% | 6.62 / 8.04 / 14.8 | 1.15 / 1.26 / 1.94 | 6.19 / 7.04 / 12.1 | 0.748 / 0.928 / 1.74 |
| rotation error, °: median / mean / 95% | 0.0995 / 0.93 / 2.79 | 0.100 / 0.95 / 2.98 | 0.100 / 0.99 / 3.01 | 0.100 / 1.05 / 3.24 |
| translation error, %: median / mean / 95% | 0.0513 / 0.398 / 1.90 | 0.0507 / 0.415 / 1.95 | 0.0510 / 0.437 / 2.06 | 0.0508 / 0.457 / 2.14 |
| scenes with rotation error above 5° | 2.67 % | 2.94 % | 3.01 % | 3.21 % |
| scenes without a pose | none | none | none | none |

* Time: 6.4 times shorter in the mean at 3σ, 7.6 times at 8 px.
* The median and the mean of the rotation error are the same for both methods. The difference of the means, LOP4P minus P3P, is +0.02° (95 % interval -0.02° to +0.07°) at 3σ and +0.06° (+0.01° to +0.10°) at 8 px.
* The 95 % value is higher with LOP4P, by +0.19° (95 % interval +0.13° to +0.25°) at 3σ and +0.22° (+0.16° to +0.29°) at 8 px. Table 2 shows that this is what running without local optimization costs; P3P pays the same when run that way.

By shape (threshold 3σ). The last column compares the two solvers under the same USAC stages (search + final polish, as in table 2), which separates the solver from the stages:

| shape | time of P3P / time of LOP4P | scenes above 5°: P3P / LOP4P | same stages: LOP4P minus P3P, points (95 % interval) |
|---|---|---|---|
| cube | 6.0 | 1.41 / 1.57 % | -0.24 (-0.49 to +0.04) |
| square | 6.3 | 4.72 / 4.76 % | -0.24 (-0.57 to +0.09) |
| two lines | 6.4 | 3.04 / 3.65 % | +0.16 (-0.14 to +0.45) |
| two planes | 6.8 | 1.52 / 1.78 % | -0.17 (-0.42 to +0.07) |

The largest gap in table 1 is on two lines (+0.6 points), the hardest shape: half of its 4-point samples are coplanar with three points on one line. Under the same stages the solvers do not differ on any shape.

The mean is about 9 times the median because of the scenes in which the object is small in the image. By the width of the object in the image, 2f / distance, in units of the noise (threshold 3σ; rotation error in degrees, median / mean / 95 %, then the share of scenes above 5°):

| width of the object in the image | scenes | `USAC_DEFAULT` (P3P) | `SOLVEPNP_LOP4P` |
|---|---|---|---|
| below 100 σ | 15,120 | 0.95 / 3.67 / 10.2; 11.8 % | 0.98 / 3.79 / 11.3; 13.1 % |
| 100 σ to 400 σ | 25,920 | 0.146 / 0.293 / 0.848; 0.2 % | 0.147 / 0.277 / 0.884; 0.2 % |
| above 400 σ | 28,080 | 0.0265 / 0.0425 / 0.114; 0.0 % | 0.0263 / 0.0432 / 0.116; 0.0 % |

Both methods are more than 5° off on mostly the same scenes: 1,470 with both, 378 only with P3P, 561 only with LOP4P.

**Table 2. The same solvers under equal USAC settings** (threshold 3σ, 23,040 scenes, all four shapes; mean time; rotation error median / mean / 95%; share of scenes above 5°)

| USAC settings | P3P | LOP4P | time of P3P / time of LOP4P |
|---|---|---|---|
| search only | 1.00 ms; 0.667 / 2.91 / 8.84°; 9.7 % | 0.30 ms; 0.556 / 2.94 / 8.59°; 8.7 % | 3.31 |
| search + final polish, 3 rounds (as `SOLVEPNP_LOP4P` runs) | 2.00 ms; 0.099 / 0.93 / 3.10°; 3.1 % | 1.27 ms; 0.099 / 1.00 / 3.03°; 3.0 % | 1.58 |
| search + local optimization + final polish (as `USAC_DEFAULT` runs) | 8.09 ms; 0.099 / 0.90 / 2.88°; 2.8 % | 6.88 ms; 0.099 / 0.93 / 2.86°; 2.8 % | 1.18 |

* Under the settings that `SOLVEPNP_LOP4P` runs with (middle line), LOP4P takes 1.27 ms against 2.00 ms for P3P, a factor of 1.6, with the same errors: the difference of the means is +0.06° (95 % interval -0.02° to +0.15°), that of the 95 % values -0.06° (-0.19° to +0.01°). The translation error leads to the same conclusion, and under these settings LOP4P is slightly better: LOP4P minus P3P, mean -0.015 percentage points (95 % interval -0.028 to -0.002), 95 % value -0.09 (-0.17 to -0.02). With the default threshold of 8 px the factor is 1.5. The gain comes from early rejection: with rejection switched off, LOP4P takes 1.9 times as long as P3P.
* Local optimization takes 6.1 ms per call with P3P, 75 % of the time of `USAC_DEFAULT`. With the final polish on, it lowers the 95 % value from 3.10° to 2.88° and the share of scenes above 5° from 3.1 % to 2.8 %; the median and the mean do not change beyond sampling noise. This is why the new solver runs without it. The same holds for P3P; changing `USAC_DEFAULT` is outside this pull request.

**Table 3. A single `solvePnP` call on four points** (f = 800 px, noise 0.5 px, 20,000 samples per line; time, then rotation error median / mean / 95%)

| method | time per call | rotation error: median / mean / 95 % | translation error, %: median / mean / 95 % | no pose |
|---|---|---|---|---|
| `SOLVEPNP_P3P` | 19 µs | 0.65° / 1.6° / 4.6° | 0.4 / 0.74 / 2.2 | 0.04 % |
| `SOLVEPNP_AP3P` | 18 µs | 0.65° / 1.6° / 4.6° | 0.4 / 0.74 / 2.2 | 0.04 % |
| `SOLVEPNP_LOP4P` | 9 µs | 0.42° / 5.6° / 24.5° | 0.26 / 1.8 / 5.4 | none |
| `SOLVEPNP_LOP4P`, the 83 % of samples with a measure of at most 9σ | | 0.42° / 3° / 2.69° | 0.25 / 0.78 / 1.4 | |
| `SOLVEPNP_P3P` on the same 83 % | | 0.65° / 1.5° / 4.22° | 0.38 / 0.67 / 2 | |

Four points in a cube of side 2, at a distance of 4 to 8.

* LOP4P takes half the time of P3P and has the lower median error. It has the higher mean and 95 % error, because it returns a grossly wrong pose more often: 5.7 % of its poses were more than 10° off. 80 % of those were mirror-image solutions, in which the four points reconstructed from the depths have the opposite handedness to the object. The method chooses among the roots of its quadratics by the distances between the points, and these are the same for an object and its mirror image; from far away the two also project to almost the same image points.
* The measure filters these cases only partly. Here the samples that pass the rule of `solvePnPRansac` have a lower 95 % error than P3P on the same samples, and still a higher mean. With more noise or a farther object the kept samples stay worse than P3P in the mean and at 95 %; for a flat object they are about equal in the mean and worse or equal at 95 % (README, "A single solve on four points").
* The other shapes show the same pattern (`calibration/accuracy_4points.cpp`). On two lines every method is worse, and P3P finds no pose for 25 % of the samples, LOP4P for 12 % (those with all four points on one line).
* So for one pose from four points, P3P and AP3P remain the safer choice, and the documentation says so. In `solvePnPRansac` a wrong pose from one sample costs one model evaluation, and tables 1 and 2 show that the result is not affected.

**Other checks**

* Without LAPACK and Eigen, USAC's non-minimal PnP solver is unavailable, so neither local optimization nor the final polish does anything, for P3P as well. LOP4P then takes 0.29 ms against 1.01 ms for `USAC_DEFAULT` (threshold 3σ, all four shapes), with rotation errors of 0.55 / 2.9 / 8.4 degrees against 0.66 / 2.9 / 8.7 (median / mean / 95 %), and no more scenes above 5° than P3P on any shape.
* On the accuracy loops of `test_solvepnp_ransac.cpp` the new flag passes between 90 % and 100 % of the cases on each row. The whole `geometry` suite passes (340 tests), with GCC 13 with and without Eigen and with clang 18 with Eigen (no compiler warnings); the PnP tests also pass on the baseline (non-AVX2) code path.

**The measure and the rejection rule.** The paper's measure m is not comparable between samples: for correct samples it grows with the angular image noise and about as 1/s², where s² is the mean squared distance between the four unit viewing rays (its median grew 11–14× when the object was 4× farther away). `solveLOP4P` returns m·s²·f in pixels (f: focal length). For correct samples this is a few times the pixel noise σ: median 2.4σ, a tenth of the samples above 22σ. With one wrong correspondence the median is about 700σ. With the factor 3 and a threshold of 3σ, the rule rejects 98 % of samples with one wrong correspondence and 20 % of correct ones (10–47 % by scene), for points in a cube or on a square. On two planes it rejects 25 % of correct samples, and on two lines 48 %, since many samples there are nearly degenerate; it still rejects 97 % of wrong ones, and RANSAC is unaffected (table 1). Factors from 1 to 10 gave the same errors within sampling noise (2.9–3.1 % of scenes above 5°); the smaller ones are faster, and without rejection the solver takes 1.9 times as long as P3P.

**Machines.**

* The OpenCV patch: every table above is from an Intel Core i7-8665U (AVX2). An earlier run on an Intel Xeon (2.1 GHz, AVX-512), on the cube and square scenes, gave practically the same errors on the same scenes (the scenes more than 5° off differed by one in 34,560) and the same time ratios (5.9 times against `USAC_DEFAULT` there, 6.2 times here on those scenes).
* The stand-alone copy of the solver ([`standalone/`](https://github.com/dlehavi/lop4p_opencv/tree/pr-v1/standalone), not part of the patch) was also run on an Apple M5 Pro (NEON, AppleClang 21), with all its tests passing.

**One sample per call against a batch.** The patch evaluates the four quadratics of one sample in four SIMD lanes, because USAC draws and tests one sample at a time. The stand-alone copy also has a batch entry point, with one sample per lane. Time of the polynomial part per sample (`standalone/bench_lop4p.cpp`, best of 9 runs):

| machine | instruction set | one sample per call (as in the patch) | batch | batch is faster by |
|---|---|---|---|---|
| Intel Core i7-8665U | SSE2 / AVX2 | 257 / 179 ns | 219 / 120 ns | 1.17 / 1.50 |
| Intel Xeon | SSE2 / AVX2 / AVX-512 | 256 / 207 / 210 ns | 215 / 124 / 93 ns | 1.19 / 1.67 / 2.26 |
| Apple M5 Pro | NEON | 82 ns | 66 ns | 1.25 |

Both layouts return identical numbers. The batch would save 0.04 to 0.12 µs per sample, against about 1.3 ms for a whole `solvePnPRansac` call. Using it would mean changing how USAC draws samples, so it is not part of this pull request.

**Refinement of the depths.** The closed form alone is inaccurate in some coplanar configurations seen from far away (section 7 of the paper shows the same). Three Gauss–Newton steps on the four depths fix most of these: 290 down to 18 imprecise poses of 1969 on exact coplanar data.

### Implementation

* `src/p4p.simd.hpp`, `src/p4p.dispatch.cpp`, `src/p4p.hpp`: the solver, dispatched at run time (`ocv_add_dispatched_file(p4p SSE2 AVX2)`; the first dispatched file of the module). It uses universal intrinsics: one `v_float64x4` in AVX2 builds, two `v_float64x2` at baseline (SSE2, NEON on AArch64), and plain C++ where OpenCV has no 2-lane double type.
* The four quadratics of the method are evaluated in the four SIMD lanes with a single formula. Lanes 0–2 relabel points 0–2, as the paper defines Q1 and Q2 from Q0. Lane 3 moves the optical axis from point 3 to point 0, so the paper's separate formula for Q3 is not needed. (The quadratic of lane 3 differs from the paper's Q3 in its second root; the two give the same statistics, see the README.)
* `src/p4p_q0_coeffs.inl`: generated straight-line code for the three coefficients, 303 operations with shared subexpressions (the paper reports 385 for separate graphs). `misc/p4p/gen_p4p_q0.py` produces it from the polynomials of Appendix B. Before writing, it checks in exact rational arithmetic that its evaluation graph equals the polynomials, and that for consistent data the true squared depths are roots of the four quadratics the solver evaluates.
* `src/usac/pnp_solver.cpp`, `src/usac/ransac_solvers.cpp`, `src/usac.hpp`: the `LOP4PSolver` minimal solver, the internal estimator value `LOP4P`, and its settings. `getIndependentInliers` assumed PnP samples of 3 points; for LOP4P it uses 4.
* Documentation for users: the reference entry of `solveLOP4P` (the measure, its distribution, the rejection rule, the accuracy of a single solve), notes for `solvePnP`, `solvePnPGeneric` and `solvePnPRansac`, a section on the PnP overview page, a paragraph in the USAC tutorial, and the paper in `geometry.bib`. The doxygen build gives no warnings.
* Documentation for maintainers: `misc/p4p/README.md` records each design choice with its measurements, and the comments at the constants summarize them. The programs behind the measurements are in [`calibration/`](https://github.com/dlehavi/lop4p_opencv/tree/pr-v1/calibration) of github.com/dlehavi/lop4p_opencv (tag `pr-v1`).

### Not tested by me

Builds with Microsoft's compiler and on ARM; the Java, Python and JavaScript bindings (the header parser accepts the new declarations); the Sphinx documentation build.

### Questions for reviewers

* **The USAC route.** `solvePnPRansac(..., SOLVEPNP_LOP4P)` uses USAC with fixed settings; `UsacParams` is not available with it (documented). Is that acceptable, or would you prefer another way to select the solver?
* **The constants.** `LOP4P_REJECT_FACTOR = 3` and `LOP4P_EST_TO_VER_TIME = 300` come from the measurements in the README.

AI disclosure: the implementation, tests and measurements were written with the help of an AI assistant (Claude), under my direction and review.

### Pull Request Readiness Checklist

See details at https://github.com/opencv/opencv/wiki/How_to_contribute#making-a-good-pull-request

- [x] I agree to contribute to the project under Apache 2 License.
- [x] To the best of my knowledge, the proposed patch is not based on a code under GPL or another license that is incompatible with OpenCV
- [x] The PR is proposed to the proper branch
- [x] There is a reference to the original bug report and related work
- [x] There is accuracy test, performance test and test data in opencv_extra repository, if applicable
      (accuracy and performance tests are included; they need no test data, so there is no opencv_extra patch)
- [x] The feature is well documented and sample code can be built with the project CMake
