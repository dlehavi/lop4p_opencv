// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Tests of the stand-alone solver. No test framework: prints one line per test and returns the
// number of failed tests.

#include "lop4p.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {

const double kPi = 3.14159265358979323846;

// Small generator with the same output on every platform.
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

struct Config
{
    double P[4][3], rays[4][3], R[3][3], t[3], depth[4];
};

void rotationFromAxisAngle(const double w[3], double R[3][3])
{
    const double th = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    const double k[3] = { w[0] / th, w[1] / th, w[2] / th }, c = std::cos(th), s = std::sin(th);
    const double K[3][3] = { { 0, -k[2], k[1] }, { k[2], 0, -k[0] }, { -k[1], k[0], 0 } };
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            R[i][j] = (i == j ? c : 0) + s * K[i][j] + (1 - c) * k[i] * k[j];
}

double rotationErrorDeg(const double A[3][3], const double B[3][3])
{
    double tr = 0;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            tr += A[i][j] * B[i][j];
    const double c = (tr - 1) / 2;
    return std::acos(c > 1 ? 1 : c < -1 ? -1 : c) * 180 / kPi;
}

enum Shape { GENERAL, COPLANAR, THREE_COLLINEAR };

// Random object 4-8 units in front of the camera (the object fits in a cube of side 2); noise in
// units of the normalized image. COPLANAR: four points on a unit circle. THREE_COLLINEAR: three
// points on a line and one anywhere.
Config randomConfig(Rng& rng, Shape shape, double noise = 0, double distance = 0)
{
    Config c;
    for (int i = 0; i < 4; i++)
        for (int k = 0; k < 3; k++)
            c.P[i][k] = rng.uniform(-1, 1);
    if (shape == COPLANAR)
        for (int i = 0; i < 4; i++)
        {
            const double angle = rng.uniform(0, 2 * kPi);
            c.P[i][0] = std::cos(angle); c.P[i][1] = std::sin(angle); c.P[i][2] = 0;
        }
    if (shape == THREE_COLLINEAR)
    {
        const double line[3][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { rng.uniform(-0.8, 0.8), 0, 0 } };
        for (int i = 0; i < 3; i++)
            for (int k = 0; k < 3; k++)
                c.P[i][k] = line[i][k];
    }
    double w[3] = { rng.gaussian(), rng.gaussian(), rng.gaussian() };
    const double scale = rng.uniform(0.01, kPi) / std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    for (int k = 0; k < 3; k++)
        w[k] *= scale;
    rotationFromAxisAngle(w, c.R);
    c.t[0] = rng.uniform(-0.5, 0.5);
    c.t[1] = rng.uniform(-0.5, 0.5);
    c.t[2] = distance > 0 ? distance : rng.uniform(4, 8);
    for (int i = 0; i < 4; i++)
    {
        double X[3];
        for (int k = 0; k < 3; k++)
            X[k] = c.R[k][0] * c.P[i][0] + c.R[k][1] * c.P[i][1] + c.R[k][2] * c.P[i][2] + c.t[k];
        c.depth[i] = X[2];
        c.rays[i][0] = X[0] / X[2] + noise * rng.gaussian();
        c.rays[i][1] = X[1] / X[2] + noise * rng.gaussian();
        c.rays[i][2] = 1;
    }
    return c;
}

const double kFocal = 800, kCx = 320, kCy = 240;   // the camera of the tests that work in pixels
void toPixels(const Config& c, double img[4][2])
{
    for (int i = 0; i < 4; i++)
    {
        img[i][0] = kFocal * c.rays[i][0] + kCx;
        img[i][1] = kFocal * c.rays[i][1] + kCy;
    }
}

int failures = 0;
void report(const char* name, bool ok, const char* detail)
{
    std::printf("%-42s %s  %s\n", name, ok ? "ok    " : "FAILED", detail);
    failures += !ok;
}

// Example 5.3 of the paper, where the depths are known exactly.
void testExample53()
{
    const double P[4][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 0, 3 } };
    const double L[4][3] = { { 2, 1, 1 }, { 17, 9, 13 }, { 11, 12, 15 }, { 8, -11, 16 } };
    const double zA[4] = { 1, 5.0 / 3, 4.0 / 3, 3 };   // depths with point 3 on the optical axis
    double rays[4][3], expected[4], scales[4];
    for (int i = 0; i < 4; i++)
    {
        rays[i][0] = L[i][0] / L[i][2];
        rays[i][1] = L[i][1] / L[i][2];
        rays[i][2] = 1;
    }
    const double n3 = std::sqrt(rays[3][0] * rays[3][0] + rays[3][1] * rays[3][1] + 1);
    for (int i = 0; i < 4; i++)   // Proposition 4.3
        expected[i] = n3 / (rays[i][0] * rays[3][0] + rays[i][1] * rays[3][1] + 1) * zA[i];
    const double m = lop4p::solveScales(P, rays, scales);
    double worst = 0;
    for (int i = 0; i < 4; i++)
        worst = std::fmax(worst, std::fabs(scales[i] / expected[i] - 1));
    char buf[100];
    std::snprintf(buf, sizeof buf, "measure %.1e, largest relative error of a depth %.1e", m, worst);
    report("example 5.3 of the paper", m < 1e-9 && worst < 1e-9, buf);
}

// Exact data, general points: nearly every sample is solved to rounding accuracy.
void testExactGeneral()
{
    Rng rng(1);
    const int n = 2000;
    int failed = 0, imprecise = 0, wrong = 0;
    for (int it = 0; it < n; it++)
    {
        const Config c = randomConfig(rng, GENERAL);
        double img[4][2], R[3][3], t[3];
        toPixels(c, img);
        if (!(lop4p::solvePose(c.P, img, kFocal, kFocal, kCx, kCy, R, t) < 1e-3))   // pixels
        {
            failed++;
            continue;
        }
        const double eR = rotationErrorDeg(R, c.R);
        const double et = std::sqrt((t[0] - c.t[0]) * (t[0] - c.t[0]) + (t[1] - c.t[1]) * (t[1] - c.t[1]) + (t[2] - c.t[2]) * (t[2] - c.t[2]));
        wrong += !(eR < 1e-2 && et < 1e-3);
        imprecise += eR > 1e-4 || et > 1e-5;
    }
    char buf[160];
    std::snprintf(buf, sizeof buf, "of %d: %d with measure above 0.001 px, %d imprecise (each at most %d), %d wrong (need 0)",
                  n, failed, imprecise, n / 200, wrong);
    report("exact poses, general points", failed <= n / 200 && imprecise <= n / 200 && wrong == 0, buf);
}

// Exact data, configurations that are degenerate for some other solvers.
void testExactSpecial(Shape shape, const char* name, int minPercent)
{
    Rng rng(0x2bad + shape);
    const int n = 1000;
    int good = 0;
    for (int it = 0; it < n; it++)
    {
        const Config c = randomConfig(rng, shape);
        double img[4][2], R[3][3], t[3];
        toPixels(c, img);
        if (std::isinf(lop4p::solvePose(c.P, img, kFocal, kFocal, kCx, kCy, R, t)))
            continue;
        const double et = std::sqrt((t[0] - c.t[0]) * (t[0] - c.t[0]) + (t[1] - c.t[1]) * (t[1] - c.t[1]) + (t[2] - c.t[2]) * (t[2] - c.t[2]));
        good += rotationErrorDeg(R, c.R) < 1e-3 && et < 1e-4;
    }
    char buf[120];
    std::snprintf(buf, sizeof buf, "%d of %d poses within 0.001 degrees and 0.0001 units (need %d)", good, n, n * minPercent / 100);
    report(name, good >= n * minPercent / 100, buf);
}

void testDegenerate()
{
    Rng rng(7);
    bool ok = true;
    for (int kind = 0; kind < 4; kind++)
    {
        Config c = randomConfig(rng, GENERAL);
        if (kind == 0)        // two coincident points
            for (int k = 0; k < 3; k++) c.P[3][k] = c.P[1][k];
        else if (kind == 1)   // all identical
            for (int i = 1; i < 4; i++) for (int k = 0; k < 3; k++) c.P[i][k] = c.P[0][k];
        else if (kind == 2)   // four on a line
            for (int i = 2; i < 4; i++) for (int k = 0; k < 3; k++) c.P[i][k] = c.P[0][k] + (i * 0.7 - 1) * (c.P[1][k] - c.P[0][k]);
        else                  // NaN input
            c.P[2][1] = std::nan("");
        double s[4] = { 1, 1, 1, 1 }, sb[1][4], mb[1];
        const double m = lop4p::solveScales(c.P, c.rays, s);
        lop4p::solveScalesBatch(&c.P, &c.rays, 1, sb, mb);
        ok = ok && std::isinf(m) && m > 0 && std::isnan(s[0]) && std::isinf(mb[0]) && mb[0] > 0 && std::isnan(sb[0][0]);
        const double img[4][2] = { { 0, 0 }, { 1, 0 }, { 0, 1 }, { 1, 1 } };
        double R[3][3], t[3];
        ok = ok && std::isinf(lop4p::solvePose(c.P, img, 800, 800, 0, 0, R, t));
    }
    report("degenerate object points give no solution", ok, "coincident, identical, collinear, NaN");
}

// The batch path on exact data: the scales are the true depths. Does not rely on solveScales.
void testBatchExact()
{
    Rng rng(21);
    const int n = 4001;
    std::vector<Config> configs(n);
    std::vector<double> P(n * 12), rays(n * 12), scales(n * 4), measures(n);
    for (int k = 0; k < n; k++)
    {
        configs[k] = randomConfig(rng, GENERAL);
        for (int i = 0; i < 12; i++)
        {
            P[k * 12 + i] = configs[k].P[i / 3][i % 3];
            rays[k * 12 + i] = configs[k].rays[i / 3][i % 3];
        }
    }
    typedef const double (*In)[4][3];
    lop4p::solveScalesBatch((In)P.data(), (In)rays.data(), n, (double (*)[4])scales.data(), measures.data());
    int precise = 0, consistent = 0;
    for (int k = 0; k < n; k++)
    {
        double worst = 0;
        for (int i = 0; i < 4; i++)
            worst = std::fmax(worst, std::fabs(scales[k * 4 + i] / configs[k].depth[i] - 1));
        precise += worst < 1e-6;
        consistent += measures[k] * lop4p::meanSquaredRayDistance(configs[k].rays) * kFocal < 1e-3;
    }
    char buf[160];
    std::snprintf(buf, sizeof buf, "of %d: %d depths within 1e-6 (need %d), %d with measure below 0.001 px (need %d)",
                  n, precise, n * 98 / 100, consistent, n * 995 / 1000);
    report("batch, exact data", precise >= n * 98 / 100 && consistent >= n * 995 / 1000, buf);
}

// The two code paths agree, for noisy and mismatched input and for any count. They do the same
// operations in the same order, so with -ffp-contract=off (as CMakeLists.txt sets, together with
// LOP4P_EXPECT_IDENTICAL) the results are identical. Without that flag the compiler may fuse a
// multiplication with an addition in one path and not in the other; near-degenerate samples amplify
// such rounding differences, so the test then looks at the distribution of the differences.
void testBatchAgreesWithSingle()
{
    Rng rng(11);
    const int n = 20003;
    std::vector<Config> configs(n);
    std::vector<double> P(n * 12), rays(n * 12), scales(n * 4), measures(n);
    for (int k = 0; k < n; k++)
    {
        Config c = randomConfig(rng, Shape(k % 3), 1e-3);
        if (k % 5 == 0)   // a wrong correspondence
        {
            c.rays[k % 4][0] = rng.uniform(-0.4, 0.4);
            c.rays[k % 4][1] = rng.uniform(-0.3, 0.3);
        }
        if (k % 997 == 0)   // two coincident points
            for (int i = 0; i < 3; i++) c.P[2][i] = c.P[0][i];
        configs[k] = c;
        for (int i = 0; i < 12; i++)
        {
            P[k * 12 + i] = c.P[i / 3][i % 3];
            rays[k * 12 + i] = c.rays[i / 3][i % 3];
        }
    }
    typedef const double (*In)[4][3];
    lop4p::solveScalesBatch((In)P.data(), (In)rays.data(), n, (double (*)[4])scales.data(), measures.data());
    int solutionMismatch = 0, far = 0, close = 0, identical = 0;
    std::vector<double> scaleDiff, measureRatio;
    for (int k = 0; k < n; k++)
    {
        double s[4];
        const double m = lop4p::solveScales(configs[k].P, configs[k].rays, s);
        if (std::isinf(m) || std::isinf(measures[k]))
        {
            const bool same = std::isinf(m) && std::isinf(measures[k]) && std::isnan(s[0]) && std::isnan(scales[k * 4]);
            solutionMismatch += !same;
            identical += same;
            continue;
        }
        double diff = 0;
        for (int i = 0; i < 4; i++)
            diff = std::fmax(diff, std::fabs(s[i] - scales[k * 4 + i]) / std::fabs(s[i]));
        scaleDiff.push_back(diff);
        measureRatio.push_back(measures[k] / m);
        diff = std::fmax(diff, std::fabs(m - measures[k]) / m);
        far += !(diff < 1e-3);
        close += diff < 1e-6;
        identical += diff == 0;
    }
    // counts that are not a multiple of the batch width
    bool tails = true;
    for (int count : { 1, 2, 3, 5, 7, 9, 13 })
    {
        std::vector<double> s2(count * 4), m2(count);
        lop4p::solveScalesBatch((In)P.data(), (In)rays.data(), count, (double (*)[4])s2.data(), m2.data());
        for (int k = 0; k < count; k++)
            tails = tails && (m2[k] == measures[k] || (std::isinf(m2[k]) && std::isinf(measures[k])));
    }
    char buf[240];
#if defined(LOP4P_BATCH_SHARED_GRAPH)
    // Point 3 comes from a different quadratic (the paper's Q3), so under noise the two paths differ
    // sample by sample, by a fraction of the effect of the noise itself, and agree on the whole.
    (void)identical; (void)close; (void)far;
    std::sort(scaleDiff.begin(), scaleDiff.end());
    std::sort(measureRatio.begin(), measureRatio.end());
    const double medianDiff = scaleDiff[scaleDiff.size() / 2], medianRatio = measureRatio[measureRatio.size() / 2];
    std::snprintf(buf, sizeof buf, "shared graph; of %d: median difference of the scales %.1e (need below 0.03), median ratio of the measures %.3f (need 0.9 to 1.1), %d disagree on \"no solution\" (at most %d)",
                  n, medianDiff, medianRatio, solutionMismatch, n / 500);
    report("batch agrees with one-at-a-time", medianDiff < 0.03 && medianRatio > 0.9 && medianRatio < 1.1 && solutionMismatch <= n / 500 && tails, buf);
#elif defined(LOP4P_EXPECT_IDENTICAL)
    (void)solutionMismatch; (void)far; (void)close;
    std::snprintf(buf, sizeof buf, "%d of %d identical (need all)", identical, n);
    report("batch identical to one-at-a-time", identical == n && tails, buf);
#else
    std::snprintf(buf, sizeof buf, "of %d: %d identical, %.1f%% agree to 1e-6 (need 80), %d differ by more than 1e-3 (at most %d), %d disagree on \"no solution\" (need 0)",
                  n, identical, 100.0 * close / n, far, n / 50, solutionMismatch);
    report("batch agrees with one-at-a-time", close >= 0.8 * n && far <= n / 50 && solutionMismatch == 0 && tails, buf);
#endif
}

// The measure returned by solvePose is in pixels: a few times the image noise for correct
// correspondences and much larger when one correspondence is wrong, at any distance of the object.
// The rule tested is the one used in RANSAC with an inlier threshold of 3 sigma: reject when the
// measure is more than 3 times the threshold.
void testMeasure()
{
    Rng rng(5);
    const double sigma = 0.5, inlierThreshold = 3 * sigma;   // pixels
    const int n = 1000;
    bool ok = true;
    char buf[200];
    int pos = 0;
    for (double distance : { 4.0, 16.0 })
    {
        int kept = 0, rejected = 0;
        std::vector<double> correct;
        for (int it = 0; it < 2 * n; it++)
        {
            const Config c = randomConfig(rng, GENERAL, sigma / kFocal, distance);
            double img[4][2], R[3][3], t[3];
            toPixels(c, img);
            if (it >= n)   // one wrong correspondence
            {
                img[it % 4][0] = rng.uniform(0, 2 * kCx);
                img[it % 4][1] = rng.uniform(0, 2 * kCy);
            }
            const double measure = lop4p::solvePose(c.P, img, kFocal, kFocal, kCx, kCy, R, t);
            const bool reject = !(measure <= 3 * inlierThreshold);
            if (it >= n)
                rejected += reject;
            else
            {
                kept += !reject;
                correct.push_back(measure);
            }
        }
        std::sort(correct.begin(), correct.end());
        const double median = correct[n / 2] / sigma;
        ok = ok && kept >= n * 75 / 100 && rejected >= n * 97 / 100 && median > 1 && median < 5;
        pos += std::snprintf(buf + pos, sizeof buf - pos, "distance %g: kept %.1f%% of correct, rejected %.1f%% of wrong, median %.1f sigma; ",
                             distance, 100.0 * kept / n, 100.0 * rejected / n, median);
    }
    report("measure separates correct from mismatched", ok, buf);
}

// solvePose on exact data: every object point lands on its image point.
void testSolvePose()
{
    Rng rng(3);
    double worst = 0;
    int solved = 0;
    const int n = 1000;
    for (int it = 0; it < n; it++)
    {
        const Config c = randomConfig(rng, GENERAL);
        const double fx = 700, fy = 720, cx = 310, cy = 250;
        double img[4][2], R[3][3], t[3], s[4];
        for (int i = 0; i < 4; i++)
        {
            img[i][0] = fx * c.rays[i][0] + cx;
            img[i][1] = fy * c.rays[i][1] + cy;
        }
        if (!(lop4p::solvePose(c.P, img, fx, fy, cx, cy, R, t, s) < 1e-3))
            continue;
        double err = 0;
        for (int i = 0; i < 4; i++)
        {
            double X[3];
            for (int k = 0; k < 3; k++)
                X[k] = R[k][0] * c.P[i][0] + R[k][1] * c.P[i][1] + R[k][2] * c.P[i][2] + t[k];
            err = std::fmax(err, std::hypot(fx * X[0] / X[2] + cx - img[i][0], fy * X[1] / X[2] + cy - img[i][1]));
            err = std::fmax(err, std::fabs(s[i] - c.depth[i]));
        }
        if (err < 1e-4)
            solved++;
        else
            worst = std::fmax(worst, err);
    }
    char buf[100];
    std::snprintf(buf, sizeof buf, "%d of %d reproject within 1e-4 px (need 995)", solved, n);
    report("solvePose, exact data", solved >= 995, buf);
}

} // namespace

int main()
{
    std::printf("lop4p tests, compiled for %s, batch width %d\n", lop4p::simdName(), lop4p::batchWidth());
    testExample53();
    testExactGeneral();
    testExactSpecial(COPLANAR, "exact poses, coplanar points", 94);
    testExactSpecial(THREE_COLLINEAR, "exact poses, three collinear points", 99);
    testDegenerate();
    testBatchExact();
    testBatchAgreesWithSingle();
    testMeasure();
    testSolvePose();
    std::printf("%s\n", failures ? "SOME TESTS FAILED" : "all tests passed");
    return failures;
}
