// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Four-point pose solver of D. Lehavi and B. Osserman, "A polynomial formula for the perspective
// four points problem", International Journal of Computer Vision 134, 133 (2026),
// https://doi.org/10.1007/s11263-025-02660-8 (arXiv:2501.13058).
//
// Plain C++11, no dependencies. Two ways to run the polynomial part:
//   solveScales       one configuration per call; its four quadratics fill four SIMD lanes
//   solveScalesBatch  many configurations; each SIMD lane holds a different configuration
// The second is faster per configuration (see README.md) and suits callers that have many samples
// at hand; the first suits callers that draw one sample at a time.
// The instruction set (AVX-512, AVX2, SSE2 or plain C++) is the one lop4p.cpp is compiled for.
//
// A "configuration" is four 3D points with a ray for each: rays[i] is any nonzero vector along the
// viewing ray of point i, pointing in front of the camera, for example (x, y, 1) with (x, y) the
// image point in normalized coordinates, or a unit vector. The solver finds scales[i] such that the
// points scales[i] * rays[i] have the same pairwise distances as objectPoints[i]. For rays
// (x, y, 1) the scales are the depths of the points.

#ifndef LOP4P_H
#define LOP4P_H

#include <cstddef>

namespace lop4p {

// Scales of one configuration.
//
// Returns the consistency measure m >= 0 of the method: the mismatch of the six squared distances
// for the best choice of roots, normalized for the size of the object. m is 0 for exact data, grows
// with image noise, and is large when a correspondence is wrong. m alone is not comparable between
// samples: for correct correspondences it grows about as 1/s^2, where
// s^2 = meanSquaredRayDistance(rays). m * s^2 * f, with f the focal length in pixels, is comparable
// with a reprojection threshold in pixels.
//
// Returns +infinity, and NaN scales, when there is no solution: the polynomials give none, two
// object points coincide, or all four object points lie on one line.
//
// Requirement: rays[i] . rays[3] != 0 and rays[i] . rays[0] != 0, which holds for any field of view
// below 180 degrees.
double solveScales(const double objectPoints[4][3], const double rays[4][3], double scales[4]);

// The same for `count` configurations: objectPoints[k], rays[k] -> scales[k], measures[k].
// The arrays may have any alignment.
// It does the same operations as solveScales, in the same order, and returns identical numbers when
// lop4p.cpp is compiled with -ffp-contract=off (otherwise the two agree up to rounding).
// Compiled with LOP4P_BATCH_SHARED_GRAPH it is faster and takes the depth of point 3 from the
// paper's own quadratic Q3: under noise that depth and the measure then differ slightly from
// solveScales, sample by sample, with the same distribution (see README.md).
void solveScalesBatch(const double (*objectPoints)[4][3], const double (*rays)[4][3], std::size_t count,
                      double (*scales)[4], double* measures);

// Configurations per SIMD register in solveScalesBatch (8, 4, 2 or 1), and the name of the
// instruction set the library was compiled for. Both are fixed at compile time.
int batchWidth();
const char* simdName();

// The angular size of a sample: the mean squared distance between the unit vectors along the four
// rays, (1/6) * sum over pairs of |u_i - u_j|^2.
double meanSquaredRayDistance(const double rays[4][3]);

// A few Gauss-Newton steps on the scales, minimizing the mismatch of the six squared distances.
// They remove most of the inaccuracy of the closed form near degenerate configurations (coplanar
// points seen from far away) and lower the error under noise. Leaves the scales unchanged when a
// step fails.
void refineScales(const double objectPoints[4][3], const double rays[4][3], double scales[4],
                  int iterations = 3);

// Absolute orientation (Horn's closed form with unit quaternions): R and t minimizing
// sum |R objectPoints[i] + t - scales[i] rays[i]|^2. R is row-major: x_camera = R x_object + t.
void poseFromScales(const double objectPoints[4][3], const double rays[4][3], const double scales[4],
                    double R[3][3], double t[3]);

// All steps for one configuration and a pinhole camera without distortion: image points in
// pixels, focal lengths fx, fy and principal point (cx, cy).
// Returns the measure in pixels, m * s^2 * (fx + fy) / 2, or +infinity when there is no pose (R, t
// and scales are then not written). `scales` may be null.
double solvePose(const double objectPoints[4][3], const double imagePoints[4][2],
                 double fx, double fy, double cx, double cy,
                 double R[3][3], double t[3], double scales[4] = nullptr);

} // namespace lop4p

#endif // LOP4P_H
