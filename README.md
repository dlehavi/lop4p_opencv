# LOP4P for OpenCV: everything in one place

Contents:

| file | what it is |
|---|---|
| `opencv-5.x-lop4p.diff` | the change, against OpenCV's `5.x` branch (checked on the head of 18 December 2026, 7c255ac0) |
| `ISSUE.md` | text for the issue to open first, laid out for OpenCV's feature-request form |
| `PR_DESCRIPTION.md` | text for the pull request (refers to issue #30950) |
| `calibration/` | the programs behind every measurement quoted in the patch and the texts; the pull request and the in-tree README link to it |
| `standalone/` | the same solver as plain C++ with no dependencies, with a second entry point that solves many configurations per call. It is not part of the OpenCV change; one paragraph of the in-tree README quotes its timing and links to it (see its `README.md`) |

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

4. Open the pull request against `5.x` with `PR_DESCRIPTION.md`. It and the in-tree README link to the
   `calibration` and `standalone` folders of this repository at the tag `pr-v1`, so nothing is attached.

## What changed since the previous version

* **Four object shapes instead of two.** Every RANSAC and single-sample measurement now also runs on
  points on two skew lines and on two planes meeting at an edge, next to the cube and the square
  (`calibration/scenes.hpp`; the cube and square scenes are unchanged). The new shapes are harder for
  both methods. Under the same USAC stages LOP4P and P3P stay equal on each shape, at 1.6 times the
  speed (pull-request text, table 1).
* **Two machines for the patch, three for the stand-alone code.** All tables are now from an Intel Core
  i7-8665U (AVX2). The earlier Xeon run (AVX-512) gives practically the same errors on the same scenes and
  the same time ratios. The stand-alone solver was also run on an Apple M5 Pro (NEON).
* **One sample per call against a batch**, on all three machines: the batch layout of the stand-alone
  code is 1.2 to 2.3 times faster per sample, which is a fraction of a microsecond per sample. The
  patch keeps the one-sample layout that USAC needs (pull-request text, "One sample per call against
  a batch").
* The patch says the same: its README (`misc/p4p/README.md`), the documentation and the comments at
  the constants now give the numbers of the four-shape run.
* `calibration/CMakeLists.txt` builds the measurement programs.

The changes of the version before:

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
The OpenCV patch was built and tested with GCC 13 and clang 18 on x86-64 (Intel Xeon with AVX-512, Intel
Core i7-8665U with AVX2). The stand-alone version was also tested on an Apple M5 Pro with AppleClang 21.
