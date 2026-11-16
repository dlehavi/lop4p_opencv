// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Effect of LOP4P_BATCH_SHARED_GRAPH on the results. With that option solveScales takes the depth of
// point 3 from Q0 with points 0 and 3 exchanged, and solveScalesBatch takes it from the paper's Q3.
// This program compares the two on noisy samples: camera f = 800 px, noise 0.5 px, 20,000 correct
// samples and 20,000 with one wrong correspondence per line. It prints the measure in pixels, the
// share of samples kept by the rule "measure <= 9 sigma", and the error of the depths before
// refinement. Each pair of numbers is solveScales / solveScalesBatch.
// (Without the option the two functions return identical numbers.)

#include "lop4p.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {

const double kPi = 3.14159265358979323846;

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
    double gaussian() { return std::sqrt(-2 * std::log(uniform(1e-300, 1))) * std::cos(2 * kPi * uniform(0, 1)); }
};

double percentile(std::vector<double> v, double p)
{
    std::sort(v.begin(), v.end());
    return v[(std::size_t)(p * (v.size() - 1))];
}

} // namespace

int main()
{
    const double f = 800, sigma = 0.5;
    const int n = 20000;
    typedef const double (*In)[4][3];
    for (int flat = 0; flat < 2; flat++)
        for (double distance : { 4.0, 16.0 })
        {
            Rng rng(17);
            std::vector<double> P(2 * n * 12), rays(2 * n * 12), batchScales(2 * n * 4), batchMeasure(2 * n), depth(2 * n * 4);
            for (int k = 0; k < 2 * n; k++)
            {
                double* Pk = &P[k * 12];
                double* rk = &rays[k * 12];
                for (int i = 0; i < 12; i++)
                    Pk[i] = (flat && i % 3 == 2) ? 0 : rng.uniform(-1, 1);
                const double w[3] = { rng.gaussian(), rng.gaussian(), rng.gaussian() };
                const double th = rng.uniform(0.01, kPi), norm = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
                const double a[3] = { w[0] / norm, w[1] / norm, w[2] / norm }, c = std::cos(th), s = std::sin(th);
                const double K[3][3] = { { 0, -a[2], a[1] }, { a[2], 0, -a[0] }, { -a[1], a[0], 0 } };
                double R[3][3];
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++)
                        R[i][j] = (i == j ? c : 0) + s * K[i][j] + (1 - c) * a[i] * a[j];
                const double t[3] = { rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5), distance };
                for (int i = 0; i < 4; i++)
                {
                    double X[3];
                    for (int u = 0; u < 3; u++)
                        X[u] = R[u][0] * Pk[i * 3] + R[u][1] * Pk[i * 3 + 1] + R[u][2] * Pk[i * 3 + 2] + t[u];
                    depth[k * 4 + i] = X[2];
                    rk[i * 3] = X[0] / X[2] + sigma / f * rng.gaussian();
                    rk[i * 3 + 1] = X[1] / X[2] + sigma / f * rng.gaussian();
                    rk[i * 3 + 2] = 1;
                }
                if (k >= n)   // the second half: one wrong correspondence
                {
                    const int i = k % 4;
                    rk[i * 3] = rng.uniform(-0.4, 0.4);
                    rk[i * 3 + 1] = rng.uniform(-0.3, 0.3);
                }
            }
            lop4p::solveScalesBatch((In)P.data(), (In)rays.data(), 2 * n, (double (*)[4])batchScales.data(), batchMeasure.data());

            std::vector<double> pxA, pxB, errA, errB, ratio;
            int keptA = 0, keptB = 0, rejectedA = 0, rejectedB = 0;
            for (int k = 0; k < 2 * n; k++)
            {
                const double (*Pk)[3] = ((In)P.data())[k];
                const double (*rk)[3] = ((In)rays.data())[k];
                double single[4];
                const double m = lop4p::solveScales(Pk, rk, single);
                const double toPixels = lop4p::meanSquaredRayDistance(rk) * f;
                const double a = m * toPixels, b = batchMeasure[k] * toPixels;
                const bool keepA = a <= 9 * sigma, keepB = b <= 9 * sigma;
                if (k >= n)
                {
                    rejectedA += !keepA;
                    rejectedB += !keepB;
                    continue;
                }
                keptA += keepA;
                keptB += keepB;
                pxA.push_back(a);
                pxB.push_back(b);
                if (std::isfinite(a) && std::isfinite(b))
                    ratio.push_back(b / a);
                double eA = 0, eB = 0;
                for (int i = 0; i < 4; i++)
                {
                    eA = std::fmax(eA, std::fabs(single[i] / depth[k * 4 + i] - 1));
                    eB = std::fmax(eB, std::fabs(batchScales[k * 4 + i] / depth[k * 4 + i] - 1));
                }
                if (keepA) errA.push_back(eA);
                if (keepB) errB.push_back(eB);
            }
            std::printf("%s, distance %2g:\n", flat ? "flat   " : "general", distance);
            std::printf("   correct samples: measure, median %.2f / %.2f px, 90%% %.1f / %.1f px; kept %.1f%% / %.1f%%\n",
                        percentile(pxA, 0.5), percentile(pxB, 0.5), percentile(pxA, 0.9), percentile(pxB, 0.9), 100.0 * keptA / n, 100.0 * keptB / n);
            std::printf("   samples with a wrong correspondence: rejected %.1f%% / %.1f%%\n", 100.0 * rejectedA / n, 100.0 * rejectedB / n);
            std::printf("   largest relative depth error of a kept sample: median %.4f / %.4f, 90%% %.3f / %.3f\n",
                        percentile(errA, 0.5), percentile(errB, 0.5), percentile(errA, 0.9), percentile(errB, 0.9));
            std::printf("   measure of the batch over measure of the single solve, per sample: 10%% %.2f, median %.2f, 90%% %.2f\n",
                        percentile(ratio, 0.1), percentile(ratio, 0.5), percentile(ratio, 0.9));
        }
    return 0;
}
