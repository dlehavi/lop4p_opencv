// LOP4P by rejection factor, with the settings of the patch (no local optimization, 3 polish rounds).
// Scenes: 500 points in a cube, on a square, on two lines or on two planes (scenes.hpp, each about 2 across),
// focal length 400-3200 px, object at a distance of 3-24,
// 30/50/70% wrong matches, noise 0.5 or 2 px. Each scene is generated once and solved by every method.
// Usage: ransac_factor <scenes per setting> <0: inlier threshold 3 sigma | 1: 8 px>   (CSV on standard output)
// One CSV line per (scene, method):
//   kind,f,d,outliers,sigma,scene,method,time_ms,ok,rot_err_deg,trans_rel_err,recall,precision
// Needs the library built with measurement_hooks.diff applied (environment variables that switch USAC's
// local optimization, the rounds of the final polish, and the rejection factor).
#include <opencv2/geometry.hpp>
#include "scenes.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace cv;

static double rotErrDeg(const Mat& rv, const Vec3d& rgt)
{
    Matx33d A, B; Rodrigues(rv, A); Rodrigues(rgt, B);
    Matx33d M = A.t() * B;
    double c = (M(0, 0) + M(1, 1) + M(2, 2) - 1) / 2;
    return std::acos(std::max(-1.0, std::min(1.0, c))) * 180 / CV_PI;
}

int main(int argc, char** argv)
{
    const int thrMode = argc > 2 ? atoi(argv[2]) : 0;   // 0: 3 sigma, 1: 8 px (default)
    const int trials = argc > 1 ? atoi(argv[1]) : 40;
    const int n = 500;
    struct MethodT { std::string name; int flag; std::string rule, est; };
    std::vector<MethodT> methods = { { "P3P_default", USAC_DEFAULT, "", "" }, { "P3P_same_route", USAC_DEFAULT, "route", "" } };
    for (const char* k : { "1", "2", "3", "5", "10", "1e9" }) methods.push_back({ std::string("k") + k, SOLVEPNP_LOP4P, k, "" });
    RNG rng(424242);
    printf("kind,f,d,outliers,sigma,scene,method,time_ms,ok,rot_err_deg,trans_rel_err,recall,precision\n");
    for (int kind = 0; kind < NUM_KINDS; kind++)
    for (double f : { 400., 800., 1600., 3200. })
    for (double d : { 3., 6., 12., 24. })
    for (double share : { 0.3, 0.5, 0.7 })
    for (double sigma : { 0.5, 2.0 })
    {
        const double cx = 0.4 * f, cy = 0.3 * f;
        const Matx33d K(f, 0, cx, 0, f, cy, 0, 0, 1);
        const int nOut = cvRound(n * share);
        for (int sc = 0; sc < trials; sc++)
        {
            Shape shape;
            shape.draw(kind, rng);
            std::vector<Point3f> P(n);
            for (int i = 0; i < n; i++)
                P[i] = shape.point<float>(i % 2, rng);   // two lines / two planes: alternate between them
            Vec3d axis(rng.gaussian(1), rng.gaussian(1), rng.gaussian(1));
            Vec3d rgt = axis * (rng.uniform(0.0, CV_PI) / norm(axis));
            Vec3d tgt(rng.uniform(-0.1, 0.1) * d, rng.uniform(-0.1, 0.1) * d, d);
            std::vector<Point2f> p;
            projectPoints(P, rgt, tgt, K, noArray(), p);
            for (int i = 0; i < n; i++)
            {
                if (i < nOut) p[i] = Point2f((float)rng.uniform(0., 2 * cx), (float)rng.uniform(0., 2 * cy));
                else p[i] += Point2f((float)rng.gaussian(sigma), (float)rng.gaussian(sigma));
            }
            for (const MethodT& m : methods)
            {
                unsetenv("OPENCV_REVIEW_LO"); unsetenv("OPENCV_REVIEW_POLISH"); unsetenv("OPENCV_LOP4P_FACTOR");
                if (m.rule == "route") { setenv("OPENCV_REVIEW_LO", "0", 1); setenv("OPENCV_REVIEW_POLISH", "3", 1); }
                else if (!m.rule.empty()) setenv("OPENCV_LOP4P_FACTOR", m.rule.c_str(), 1);
                Mat rvec, tvec;
                std::vector<int> inliers;
                const auto t0 = std::chrono::steady_clock::now();
                bool ok = solvePnPRansac(P, p, K, noArray(), rvec, tvec, false, 10000, float(thrMode == 0 ? 3 * sigma : 8.0), 0.999,
                                         inliers, m.flag);
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                double re = 180, te = 1e9, recall = 0, precision = 0;
                if (ok && !rvec.empty())
                {
                    re = rotErrDeg(rvec, rgt);
                    te = norm(Vec3d(tvec) - tgt) / norm(tgt);
                    int good = 0;
                    for (int i : inliers) good += i >= nOut;
                    recall = double(good) / (n - nOut);
                    precision = inliers.empty() ? 0 : double(good) / inliers.size();
                }
                printf("%d,%g,%g,%g,%g,%d,%s,%.4f,%d,%.5g,%.5g,%.4f,%.4f\n", kind, f, d, share, sigma, sc, m.name.c_str(), ms,
                       (int)ok, re, te, recall, precision);
            }
        }
        fflush(stdout);
    }
    return 0;
}
