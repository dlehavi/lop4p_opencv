**Title:** geometry: four-point pose solver of Lehavi–Osserman (SOLVEPNP_LOP4P, solveLOP4P)

Discussed in #ISSUE_NUMBER.  <!-- replace with the number of the issue -->

### Summary

Adds the perspective-four-point solver of D. Lehavi and B. Osserman, "A polynomial formula for the perspective four points problem", International Journal of Computer Vision 134, 133 (2026), https://doi.org/10.1007/s11263-025-02660-8 (arXiv:2501.13058).

The method finds the depths of the four points by explicit polynomial formulas, which reduces the problem to absolute orientation. The first part of the computation also gives a consistency measure, so RANSAC samples that contain a mismatched point can be rejected before their pose is computed.

New API (no existing public function or struct changes):

* `SOLVEPNP_LOP4P` for `solvePnP`, `solvePnPGeneric` (exactly 4 points, 0 or 1 solution) and `solvePnPRansac`. The name carries the authors' initials, as in `CALIB_HAND_EYE_TSAI`, since there are other four-point methods.
* `double solveLOP4P(objectPoints, imagePoints, cameraMatrix, distCoeffs, rvec, tvec, depths = noArray())`. It returns the consistency measure in pixels, or +infinity when no pose is found (two object points coincide, or all four lie on one line).

`solvePnPRansac(..., SOLVEPNP_LOP4P)` with more than 4 points runs USAC with a new minimal solver on samples of 4 points:

* a sample is rejected before its pose is computed when its measure is more than 3 times `reprojectionError` (about 0.2 µs, against about 3.6 µs for a pose);
* the search runs without local optimization, and the best pose is polished on its inliers at the end.

### Results

In short, against `solvePnPRansac` with `USAC_DEFAULT`: 5.9 times faster, with the same median and mean error and a slightly higher 95% error (3.2° against 3.0°). Under equal USAC settings LOP4P is about 1.6 times faster than P3P with the same errors. As a single solve on four noisy points it is typically more accurate than P3P but more often grossly wrong (table 3).

How the numbers are stated:

* Rotation error: the angle between the estimated and the true rotation. Translation error: the distance between the estimated and the true translation, in percent of the true distance.
* Each is given as **median / mean / 95%**: half of the cases are below the median, 19 of 20 are below the 95% value. The mean is far above the median in every table, because a few percent of the poses are grossly wrong and dominate it.
* The statistics are over all cases of a table, none left out.
* Synthetic data; 5.x built with Eigen; one core of an Intel Xeon (2.1 GHz, with AVX-512).
* RANSAC scenes: 500 points in a cube of side 2 or on a square of side 2; focal length 400 to 3200 px; object at a distance of 3 to 24; 30, 50 or 70 % wrong matches; noise σ of 0.5 or 2 px. `reprojectionError` is 3σ, or the default 8 px where stated.

The settings that are compared. A call of `solvePnPRansac` through USAC has up to three stages, and the tables differ in which of them run:

1. **Search**: draw a minimal sample (3 points and a fourth to choose among the solutions for P3P, 4 points for LOP4P), compute its pose, count the points that agree, keep the best. With LOP4P a sample whose measure is too large is dropped before its pose is computed.
2. **Local optimization** (optional): each time a better pose is found, solve again up to 10 times on random groups of 12 of its inliers with the non-minimal solver (DLS), and keep any improvement.
3. **Final polish** (optional): after the search, solve on all inliers of the best pose with the non-minimal solver (3 rounds).

* `USAC_DEFAULT` runs all three with P3P. This is what users get today, and it is the reference of table 1.
* `SOLVEPNP_LOP4P` runs stages 1 and 3 with the new solver. This is what the pull request adds.
* Table 2 runs both solvers under the same stages, to separate the effect of the solver from the effect of the stages.
* Stages 2 and 3 need OpenCV built with LAPACK or Eigen; without them they do nothing, for either solver ("Other checks").
* Table 3 is not RANSAC: one `solvePnP` call on exactly four points.

**Table 1. `solvePnPRansac`, the code as it is** (34,560 scenes per threshold)

| | `USAC_DEFAULT` (P3P), 3σ | `SOLVEPNP_LOP4P`, 3σ | `USAC_DEFAULT` (P3P), 8 px | `SOLVEPNP_LOP4P`, 8 px |
|---|---|---|---|---|
| time per call, ms: median / mean / 95% | 5.91 / 7.26 / 13.8 | 1.07 / 1.24 / 2.12 | 5.33 / 6.21 / 11.1 | 0.808 / 0.946 / 2.06 |
| rotation error, °: median / mean / 95% | 0.105 / 1.28 / 2.99 | 0.106 / 1.27 / 3.2 | 0.106 / 1.36 / 3.3 | 0.106 / 1.39 / 3.42 |
| translation error, %: median / mean / 95% | 0.0508 / 0.381 / 1.81 | 0.0502 / 0.393 / 1.87 | 0.0507 / 0.421 / 1.96 | 0.0506 / 0.427 / 2 |
| scenes with rotation error above 5° | 3.07 % | 3.17 % | 3.41 % | 3.39 % |
| scenes without a pose | none | none | none | none |

* Time: 5.9 times shorter in the mean at 3σ, 6.6 times at 8 px.
* The median and the mean of the rotation error are the same for both methods. The difference of the means, LOP4P minus P3P, is -0.01° (95 % interval -0.11° to +0.08°) at 3σ and +0.03° (95 % interval -0.06° to +0.12°) at 8 px.
* The 95 % value is higher with LOP4P, by +0.20° (95 % interval +0.11° to +0.28°) at 3σ and +0.11° (95 % interval +0.01° to +0.23°) at 8 px. Table 2 shows that this is what running without local optimization costs; P3P pays the same when run that way.
* The mean is about 12 times the median because of the scenes in which the object is small in the image. By the width of the object in the image, 2f / distance, in units of the noise (threshold 3σ; rotation error in degrees, median / mean / 95 %, then the share of scenes above 5°):

| width of the object in the image | scenes | `USAC_DEFAULT` (P3P) | `SOLVEPNP_LOP4P` |
|---|---|---|---|
| below 100 σ | 7,560 | 0.974 / 5.15 / 13.6; 13.3 % | 1.01 / 5.14 / 14.1; 13.8 % |
| 100 σ to 400 σ | 12,960 | 0.151 / 0.36 / 1.02; 0.4 % | 0.152 / 0.328 / 1.06; 0.4 % |
| above 400 σ | 14,040 | 0.0276 / 0.0494 / 0.141; 0.0 % | 0.0273 / 0.0516 / 0.144; 0.0 % |

  Both methods are more than 5° off on mostly the same scenes: 838 with both, 222 only with P3P, 256 only with LOP4P.

**Table 2. The same solvers under equal USAC settings** (threshold 3σ, 11,520 scenes; mean time; rotation error median / mean / 95%; share of scenes above 5°)

| USAC settings | P3P | LOP4P | time of P3P / time of LOP4P |
|---|---|---|---|
| search only | 0.99 ms; 0.715 / 4.16 / 12.7°; 11.4 % | 0.34 ms; 0.583 / 4.33 / 13.1°; 10.3 % | 2.95 |
| search + final polish, 3 rounds (as `SOLVEPNP_LOP4P` runs) | 1.89 ms; 0.105 / 1.23 / 3.26°; 3.3 % | 1.20 ms; 0.105 / 1.35 / 3.11°; 3.1 % | 1.57 |
| search + local optimization + final polish (as `USAC_DEFAULT` runs) | 7.11 ms; 0.104 / 1.21 / 3.03°; 3.0 % | 6.17 ms; 0.105 / 1.26 / 2.93°; 2.9 % | 1.15 |

* Under the settings that `SOLVEPNP_LOP4P` runs with (middle line), LOP4P takes 1.20 ms against 1.89 ms for P3P, a factor of 1.6, with the same errors: the difference of the means is +0.11° (95 % interval -0.04° to +0.27°), that of the 95 % values -0.15° (95 % interval -0.32° to 0.00°). With the default threshold of 8 px the factor is 1.5. The gain comes from early rejection: with rejection switched off, LOP4P takes 2.2 times as long as P3P.
* Local optimization takes 5.2 ms per call with P3P, 73 % of the time of `USAC_DEFAULT`. With the final polish on, it lowers the 95 % value from 3.26° to 3.03° and the share of scenes above 5° from 3.3 % to 3.0 %; the median and the mean do not change beyond sampling noise. This is why the new solver runs without it. The same holds for P3P; changing `USAC_DEFAULT` is outside this pull request.

**Table 3. A single `solvePnP` call on four points** (f = 800 px, noise 0.5 px, 20,000 samples per line; time, then rotation error median / mean / 95%)

| method | time per call | rotation error: median / mean / 95 % | translation error, %: median / mean / 95 % | no pose |
|---|---|---|---|---|
| `SOLVEPNP_P3P` | 16 µs | 0.65° / 1.6° / 4.6° | 0.4 / 0.74 / 2.2 | 0.04 % |
| `SOLVEPNP_AP3P` | 15 µs | 0.65° / 1.6° / 4.6° | 0.4 / 0.74 / 2.2 | 0.04 % |
| `SOLVEPNP_LOP4P` | 8 µs | 0.42° / 5.6° / 24.5° | 0.26 / 1.8 / 5.4 | none |
| `SOLVEPNP_LOP4P`, the 83 % of samples with a measure of at most 9σ | | 0.42° / 3° / 2.69° | 0.25 / 0.78 / 1.4 | |
| `SOLVEPNP_P3P` on the same 83 % | | 0.65° / 1.5° / 4.22° | 0.38 / 0.67 / 2 | |

Four points in a cube of side 2, at a distance of 4 to 8.

* LOP4P takes half the time of P3P and has the lower median error. It has the higher mean and 95 % error, because it returns a grossly wrong pose more often: 5.7 % of its poses were more than 10° off. 80 % of those were mirror-image solutions, in which the four points reconstructed from the depths have the opposite handedness to the object. The method chooses among the roots of its quadratics by the distances between the points, and these are the same for an object and its mirror image; from far away the two also project to almost the same image points.
* The measure filters these cases only partly. Here the samples that pass the rule of `solvePnPRansac` have a lower 95 % error than P3P on the same samples, and still a higher mean. With more noise or a farther object the kept samples stay worse than P3P in the mean and at 95 %; for a flat object they are about equal in the mean and worse or equal at 95 % (README, "A single solve on four points").
* So for one pose from four points, P3P and AP3P remain the safer choice, and the documentation says so. In `solvePnPRansac` a wrong pose from one sample costs one model evaluation, and tables 1 and 2 show that the result is not affected.

**Other checks**

* Without LAPACK and Eigen, USAC's non-minimal PnP solver is unavailable, so neither local optimization nor the final polish does anything, for P3P as well. LOP4P then takes 0.33 ms against 0.99 ms for `USAC_DEFAULT` (threshold 3σ), with rotation errors of 0.58 / 4.3 / 12 degrees against 0.7 / 4.2 / 12 (median / mean / 95 %).
* On the accuracy loops of `test_solvepnp_ransac.cpp` the new flag passes between 90 % and 100 % of the cases on each row. The whole `geometry` suite passes (340 tests), with GCC 13 with and without Eigen and with clang 18 with Eigen (no compiler warnings); the PnP tests also pass on the baseline (non-AVX2) code path.

**The measure and the rejection rule.** The paper's measure m is not comparable between samples: for correct samples it grows with the angular image noise and about as 1/s², where s² is the mean squared distance between the four unit viewing rays (its median grew 11–14× when the object was 4× farther away). `solveLOP4P` returns m·s²·f in pixels (f: focal length). For correct samples this is a few times the pixel noise σ: median 2.4σ, a tenth of the samples above 22σ. With one wrong correspondence the median is about 700σ. With the factor 3 and a threshold of 3σ, the rule rejects 98 % of samples with one wrong correspondence and 20 % of correct ones (10–47 % by scene). Factors from 1 to 10 gave the same errors within sampling noise (3.2–3.4 % of scenes above 5°); the smaller ones are faster, and without rejection the solver takes 2.2 times as long as P3P.

**Refinement of the depths.** The closed form alone is inaccurate in some coplanar configurations seen from far away (section 7 of the paper shows the same). Three Gauss–Newton steps on the four depths fix most of these: 290 down to 18 imprecise poses of 1969 on exact coplanar data.

### Implementation

* `src/p4p.simd.hpp`, `src/p4p.dispatch.cpp`, `src/p4p.hpp`: the solver, dispatched at run time (`ocv_add_dispatched_file(p4p SSE2 AVX2)`; the first dispatched file of the module). It uses universal intrinsics: one `v_float64x4` in AVX2 builds, two `v_float64x2` at baseline (SSE2, NEON on AArch64), and plain C++ where OpenCV has no 2-lane double type.
* The four quadratics of the method are evaluated in the four SIMD lanes with a single formula. Lanes 0–2 relabel points 0–2, as the paper defines Q1 and Q2 from Q0. Lane 3 moves the optical axis from point 3 to point 0, so the paper's separate formula for Q3 is not needed. (The quadratic of lane 3 differs from the paper's Q3 in its second root; the two give the same statistics, see the README.)
* `src/p4p_q0_coeffs.inl`: generated straight-line code for the three coefficients, 303 operations with shared subexpressions (the paper reports 385 for separate graphs). `misc/p4p/gen_p4p_q0.py` produces it from the polynomials of Appendix B. Before writing, it checks in exact rational arithmetic that its evaluation graph equals the polynomials, and that for consistent data the true squared depths are roots of the four quadratics the solver evaluates.
* `src/usac/pnp_solver.cpp`, `src/usac/ransac_solvers.cpp`, `src/usac.hpp`: the `LOP4PSolver` minimal solver, the internal estimator value `LOP4P`, and its settings. `getIndependentInliers` assumed PnP samples of 3 points; for LOP4P it uses 4.
* Documentation for users: the reference entry of `solveLOP4P` (the measure, its distribution, the rejection rule, the accuracy of a single solve), notes for `solvePnP`, `solvePnPGeneric` and `solvePnPRansac`, a section on the PnP overview page, a paragraph in the USAC tutorial, and the paper in `geometry.bib`. The doxygen build gives no warnings.
* Documentation for maintainers: `misc/p4p/README.md` records each design choice with its measurements, and the comments at the constants summarize them. The programs behind the measurements are attached to this pull request.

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
