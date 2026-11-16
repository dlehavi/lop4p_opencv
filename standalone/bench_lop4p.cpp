// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Time per configuration of the polynomial part (object points and rays in, scales and measure out):
//   solveScales        one configuration per call, its four quadratics in four SIMD lanes
//   solveScalesBatch   each SIMD lane holds a different configuration
//   the library published with the paper (optional): compile with -DLOP4P_PAPER_LIBRARY, add the
//   directory of four_pts_compatible_config.h to the include path and link its .cc file. With GCC 13
//   that file needs its `values` table enlarged from 172 rows (the evaluation graph has 173).
//
// Usage: bench_lop4p [configurations = 200000] [repetitions = 9]. Prints the best repetition.

#include "lop4p.h"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#ifdef LOP4P_PAPER_LIBRARY
#include <array>
#include <iostream>
#include <sstream>
#include "four_pts_compatible_config.h"
#endif

namespace {

struct Rng
{
    std::uint64_t s;
    explicit Rng(std::uint64_t seed) : s(seed) {}
    std::uint64_t next()
    {
        s += 0x9e3779b97f4a7c15ULL;
        std::uint64_t z = s;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform(double lo, double hi) { return lo + (hi - lo) * ((next() >> 11) * (1.0 / 9007199254740992.0)); }
    double gaussian() { return std::sqrt(-2 * std::log(uniform(1e-300, 1))) * std::cos(6.283185307179586 * uniform(0, 1)); }
};

template <class F> double bestNanoseconds(int repetitions, std::size_t count, F run)
{
    double best = 1e300;
    for (int r = 0; r < repetitions; r++)
    {
        const auto t0 = std::chrono::steady_clock::now();
        run();
        const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
        if (ns < best)
            best = ns;
    }
    return best / count;
}

} // namespace

int main(int argc, char** argv)
{
    const std::size_t n = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 200000;
    const int repetitions = argc > 2 ? std::atoi(argv[2]) : 9;

    // Random objects 4-8 units away, seen by a camera of focal length 800 px with 1 px noise.
    std::vector<double> P(n * 12), rays(n * 12), scales(n * 4), measures(n);
    Rng rng(2026);
    for (std::size_t k = 0; k < n; k++)
    {
        double w[3] = { rng.gaussian(), rng.gaussian(), rng.gaussian() };
        const double th = rng.uniform(0.01, 3.14), norm = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
        const double a[3] = { w[0] / norm, w[1] / norm, w[2] / norm }, c = std::cos(th), s = std::sin(th);
        const double K[3][3] = { { 0, -a[2], a[1] }, { a[2], 0, -a[0] }, { -a[1], a[0], 0 } };
        double R[3][3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                R[i][j] = (i == j ? c : 0) + s * K[i][j] + (1 - c) * a[i] * a[j];
        const double t[3] = { rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5), rng.uniform(4, 8) };
        for (int i = 0; i < 4; i++)
        {
            double* X = &P[k * 12 + i * 3];
            for (int j = 0; j < 3; j++)
                X[j] = rng.uniform(-1, 1);
            double Y[3];
            for (int j = 0; j < 3; j++)
                Y[j] = R[j][0] * X[0] + R[j][1] * X[1] + R[j][2] * X[2] + t[j];
            rays[k * 12 + i * 3] = Y[0] / Y[2] + rng.gaussian() / 800;
            rays[k * 12 + i * 3 + 1] = Y[1] / Y[2] + rng.gaussian() / 800;
            rays[k * 12 + i * 3 + 2] = 1;
        }
    }
    typedef const double (*In)[4][3];
    const In objectPoints = (In)P.data(), rayPtr = (In)rays.data();
    double (*scalePtr)[4] = (double (*)[4])scales.data();

    double sumSingle = 0, sumBatch = 0;
    const double single = bestNanoseconds(repetitions, n, [&] {
        double sum = 0;
        for (std::size_t k = 0; k < n; k++)
            sum += lop4p::solveScales(objectPoints[k], rayPtr[k], scalePtr[k]);
        sumSingle = sum;
    });
    const double batch = bestNanoseconds(repetitions, n, [&] {
        lop4p::solveScalesBatch(objectPoints, rayPtr, n, scalePtr, measures.data());
        double sum = 0;
        for (std::size_t k = 0; k < n; k++)
            sum += measures[k];
        sumBatch = sum;
    });
    std::printf("compiled for %s; %zu configurations, best of %d repetitions\n", lop4p::simdName(), n, repetitions);
    std::printf("  one configuration per call (4 lanes = its 4 quadratics): %7.1f ns per configuration\n", single);
    std::printf("  batch (%d lanes = %d configurations):                      %7.1f ns per configuration  (%.2f times faster)\n",
                lop4p::batchWidth(), lop4p::batchWidth(), batch, single / batch);
    std::printf("  sums of the measures: %.10g and %.10g\n", sumSingle, sumBatch);

#ifdef LOP4P_PAPER_LIBRARY
    std::vector<std::array<std::array<double, 3>, 4> > pts(n);
    std::vector<std::array<std::array<float, 2>, 4> > planar(n);
    for (std::size_t k = 0; k < n; k++)
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 3; j++)
                pts[k][i][j] = P[k * 12 + i * 3 + j];
            planar[k][i][0] = (float)rays[k * 12 + i * 3];
            planar[k][i][1] = (float)rays[k * 12 + i * 3 + 1];
        }
    FourPtsCompatibleConfig paper;
    {
        std::ostringstream quiet;   // Init prints the sizes of its tables
        std::streambuf* old = std::cout.rdbuf(quiet.rdbuf());
        paper.Init();
        std::cout.rdbuf(old);
    }
    std::vector<std::array<double, 4> > res(n);
    std::vector<double> errs(n);
    double sumPaper = 0;
    const double paperTime = bestNanoseconds(repetitions, n, [&] {
        for (std::size_t k = 0; k < n; k += paper.batch_size())
            paper.EstimateErr(pts, planar, (unsigned)k, &res, &errs);
        double sum = 0;
        for (std::size_t k = 0; k < n; k++)
            sum += errs[k];
        sumPaper = sum;
    });
    std::printf("  library published with the paper (batches of %u):        %7.1f ns per configuration\n", paper.batch_size(), paperTime);
    std::printf("  its sum of the measures: %.10g (rays in single precision there)\n", sumPaper);
#endif
    return 0;
}
