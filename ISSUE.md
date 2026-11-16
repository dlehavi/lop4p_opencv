<!-- OpenCV's feature-request form has a title and two text fields. -->

**Title:** Four-point pose solver with early rejection of inconsistent samples (SOLVEPNP_LOP4P)

## Field 1: Describe the feature and motivation

I'd like to contribute the perspective-four-point method from my paper with Brian Osserman, "A polynomial formula for the perspective four points problem", International Journal of Computer Vision 134, 133 (2026), https://doi.org/10.1007/s11263-025-02660-8 (arXiv:2501.13058).

The method finds the depths of the four points by explicit polynomial formulas, which reduces the problem to absolute orientation. The first part of the computation also gives a measure of how consistent the four correspondences are, in less than a tenth of the time of the whole pose. In RANSAC, a sample that contains a mismatched point can therefore be dropped before its pose is computed.

The change is implemented against 5.x, in the `geometry` module:

* `SOLVEPNP_LOP4P` for `solvePnP` and `solvePnPGeneric` (exactly 4 points, 0 or 1 solution). The name carries the authors' initials, as in `CALIB_HAND_EYE_TSAI`, since there are other four-point methods.
* `double solveLOP4P(objectPoints, imagePoints, cameraMatrix, distCoeffs, rvec, tvec, depths = noArray())`, which returns the consistency measure in pixels.
* A USAC minimal solver. `solvePnPRansac(..., SOLVEPNP_LOP4P)` with more than 4 points runs USAC with it, and rejects a sample when its measure is more than 3 times `reprojectionError`.

**Measurements.** 34,560 synthetic scenes: 500 points in a cube of side 2 or on a square of side 2, focal length 400–3200 px, object at a distance of 3–24, 30–70 % wrong matches, noise σ of 0.5 or 2 px, `reprojectionError` = 3σ. OpenCV built with Eigen, one core. The rotation error is the angle between the estimated and the true rotation; the three numbers are its median, its mean and the value that 95 % of the scenes are below, over all scenes.

The two lines differ in the solver and in the stages USAC runs. `USAC_DEFAULT` uses P3P and runs the search, local optimization (re-solving on groups of inliers whenever a better pose is found) and a final polish on all inliers. `SOLVEPNP_LOP4P` uses the new solver and runs the search and the final polish.

| `solvePnPRansac` with | mean time per call | rotation error: median / mean / 95 % | scenes above 5° |
|---|---|---|---|
| `USAC_DEFAULT` (P3P) | 7.3 ms | 0.105° / 1.28° / 2.99° | 3.1 % |
| `SOLVEPNP_LOP4P` | 1.2 ms | 0.106° / 1.27° / 3.2° | 3.2 % |

With the default `reprojectionError` of 8 px: 6.2 ms and 0.106° / 1.36° / 3.3° against 0.9 ms and 0.106° / 1.39° / 3.42°. The mean is far above the median for both methods because of the scenes in which the object is small in the image: where it is less than 100σ across, 13 % of the poses are more than 5° off with P3P and 14 % with LOP4P.

Most of that factor of 6 comes from a setting, not from the solver: with `SOLVEPNP_LOP4P`, USAC runs without local optimization and only polishes the final pose on its inliers. P3P under the same setting takes 1.9 ms, so the solver's own gain is about 1.6×, with the same errors. The higher 95 % value (3.2° against 3.0°) is what dropping local optimization costs, with either solver.

Two questions before I open the pull request:

1. **Main repository or opencv_contrib?** The change adds a minimal solver and an estimator value inside USAC, which contrib cannot reach.
2. **Is the routing acceptable?** `solvePnPRansac(..., SOLVEPNP_LOP4P)` uses USAC, not the legacy RANSAC loop (whose per-sample `solvePnP` call hides the solver's speed), and it switches local optimization off. No public parameters or structs change.

## Field 2: Additional context

* **A side observation about `USAC_DEFAULT` for PnP.** In the same tests local optimization took 73 % of the time of a call with `USAC_DEFAULT`. Once the final polish was on, it lowered the 95 % value of the rotation error from 3.3° to 3.0° and left the median and the mean unchanged (P3P: 7.1 ms with it, 1.9 ms without). I can open a separate issue with the numbers if that is of interest.
* **A single solve on four points.** For one `solvePnP` call on four noisy points, LOP4P takes about 8 µs against 16 µs for P3P and has the lower median error (0.42° against 0.65° for points in a cube at 0.5 px noise). It returns a grossly wrong pose more often: mean 5.6° against 1.6°, 95 % value 24.5° against 4.6°. Most of these are mirror-image solutions. The documentation recommends P3P and AP3P for that use. In RANSAC such a pose costs one model evaluation and does not affect the results above.
* **Builds without LAPACK and Eigen.** USAC's non-minimal PnP solver is not available there, so neither refinement does anything, for P3P as well. LOP4P then takes 0.33 ms against 0.99 ms for `USAC_DEFAULT` (threshold 3σ), with rotation errors of 0.58 / 4.3 / 12 degrees against 0.7 / 4.2 / 12 (median / mean / 95 %).
* **Included:** accuracy tests, perf tests without regression data, documentation (reference entry, PnP overview page, USAC tutorial, bibliography), and a README with the measurements behind each constant. The whole `geometry` test suite passes with and without Eigen.
* The solver core uses universal intrinsics, dispatched for AVX2 and baseline. Its coefficient code is generated by a script from the polynomials printed in the paper.
* The method is not patented.
* AI disclosure: the implementation was written with the help of an AI assistant (Claude), under my direction and review.
