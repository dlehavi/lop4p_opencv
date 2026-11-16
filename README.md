# LOP4P for OpenCV: everything in one place

Contents:

| file | what it is |
|---|---|
| `opencv-5.x-lop4p.diff` | the change, against OpenCV's `5.x` branch (checked on the head of 12 November 2026) |
| `ISSUE.md` | text for the issue to open first, laid out for OpenCV's feature-request form |
| `PR_DESCRIPTION.md` | text for the pull request; fill in the issue number |
| `calibration/` | the programs behind every measurement quoted in the patch and the texts; attach it to the pull request (the in-tree README refers to it) |
| `standalone/` | the same solver as plain C++ with no dependencies, with a second entry point that solves many configurations per call. It is not part of the OpenCV change; one paragraph of the in-tree README quotes its timing, so attach it too (see its `README.md`) |

## Steps

1. Post `ISSUE.md` as a feature request at https://github.com/opencv/opencv/issues and wait for an answer on its
   two questions.
2. In a clone of your fork of OpenCV:

       git checkout -b geometry-lop4p origin/5.x
       git apply opencv-5.x-lop4p.diff
       git add -A && git commit

3. Build and test before pushing. Eigen or LAPACK makes USAC's final polish active:

       cmake <opencv> -DBUILD_LIST=geometry,ts -DBUILD_TESTS=ON -DBUILD_PERF_TESTS=ON
       make opencv_test_geometry opencv_perf_geometry
       ./bin/opencv_test_geometry --gtest_filter='*LOP4P*:*PnP*'

4. Open the pull request against `5.x` with `PR_DESCRIPTION.md`, and attach the `calibration` and `standalone`
   folders as one zip (the in-tree README refers to both).

## What changed since the previous version

* **New folder `standalone/`.** The solver as plain C++ with no dependencies, with tests, a timing program
  and a second entry point that solves many configurations per call (each SIMD lane holds a different
  configuration). That layout is the faster one; `standalone/README.md` has the numbers.
* **The comparison with P3P is restated.** Every table now gives the median, the mean and the 95% value of
  the rotation error (and of the translation error where it adds something), over all cases, with the
  definitions stated once at the top. Earlier texts gave a share of "failed" scenes and the median over
  the remaining ones.
* **More data.** The `solvePnPRansac` comparison is on 34,560 scenes per threshold (was 11,520), and all
  timings were taken again on one machine.
* **New measurement: a single solve on four points** (`calibration/accuracy_4points.cpp`), with LOP4P
  against P3P, AP3P, SQPNP and IPPE. It shows where LOP4P is worse: see the pull-request text, table 3.
  The reference entry of `solveLOP4P` says so too.
* **The generator checks the formulas against geometry**, in exact arithmetic: for consistent data the
  true squared depths are roots of the four quadratics the solver evaluates. The header comment of the
  generated file now matches what the generator writes.
* Texts: distances are given in the units of the object (side 2), no longer as "object sizes".

## Not tested

Builds with Microsoft's compiler and on ARM; the Java, Python and JavaScript bindings; the Sphinx
documentation build of 5.x. OpenCV's automatic builds will show these on the pull request.
The OpenCV patch was built and tested with GCC 13 and clang 18 on x86-64. The stand-alone version was
also tested on an Apple M5 Pro with AppleClang 21.
