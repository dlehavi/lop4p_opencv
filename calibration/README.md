# Programs behind the measurements

These produced the numbers in `modules/geometry/misc/p4p/README.md`, in the documentation and in the
pull-request text. All use synthetic data with fixed random seeds, on the four object shapes of
`scenes.hpp` (cube, square, two lines, two planes). `CMakeLists.txt` builds them against OpenCV 5.x with
the patch applied; the numbers quoted with a final polish need OpenCV built with Eigen or LAPACK.

How the errors are stated, in every table: the rotation error is the angle between the estimated and
the true rotation; the translation error is the distance between the estimated and the true translation,
in percent of the true distance. Each is given as median / mean / 95% (the value 19 of 20 cases are
below), over all cases, none left out.

| program | what it measures | analysis |
|---|---|---|
| `ransac_final.cpp` | `solvePnPRansac`: `USAC_DEFAULT` (P3P) against `SOLVEPNP_LOP4P`, on the patched library as it is (`ransac_final 180 0 > final_eigen_3sigma.csv`, `ransac_final 180 1 > final_eigen_8px.csv`; 69,120 scenes each) | `python3 analyze_final.py final_eigen_3sigma.csv final_eigen_8px.csv` |
| `ransac_stages.cpp` | both solvers with USAC's local optimization and final polish switched on and off (`ransac_stages 60 0 > stages_3sigma.csv`, `ransac_stages 30 1 > stages_8px.csv`) | `python3 analyze_stages.py stages_3sigma.csv stages_8px.csv` |
| `ransac_factor.cpp` | LOP4P by rejection factor, under the settings of the patch (`ransac_factor 30 0 > factor_3sigma.csv`, `ransac_factor 30 1 > factor_8px.csv`) | `python3 analyze_factor.py factor_3sigma.csv factor_8px.csv` |
| `accuracy_4points.cpp` | accuracy of a single `solvePnP` call on 4 points: P3P, AP3P, LOP4P, SQPNP and (flat objects) IPPE on the same points; LOP4P and P3P again on the samples that pass the rejection rule; the share of mirror-image solutions | prints a table |
| `sample_stats.cpp` | the measure of single correct and single wrong 4-point samples, over cameras, distances, noise levels and shapes (`sample_stats 2000 > samples.csv`, 512,000 samples) | `python3 analyze_measure.py` |
| `refine_steps.cpp` | 0 to 10 refinement steps after the closed form, single 4-point solves | prints a table |
| `est_to_ver.cpp` | time of a rejected and of an accepted sample, and of checking one point | prints a table |
| `timing_4points.cpp` | time of `solvePnP` on 4 points with each 4-point method, through the public interface | prints a table |

`ransac_stages` and `ransac_factor` need the library built with `measurement_hooks.diff` applied on top of
the patch. It adds three environment variables to USAC's PnP entry point and is not part of the patch.

`refine_steps` and `est_to_ver` call internal functions (`cv::p4p::...`), so they link the object files
`p4p.dispatch.cpp.o` and `p4p.avx2.cpp.o` of the `opencv_geometry` build in addition to the libraries.

The comparison of the two SIMD layouts (one sample per call against many samples per call) uses the
stand-alone copy of the solver in `../standalone` (`bench_lop4p.cpp`).
