// Effect of the number of Gauss-Newton steps on the depths (p4p::refineScales), from 0 (closed form only)
// upwards, on single 4-point solves. Uses the solver's internal functions (links its object files).
// "bad": pose off by more than 1e-3 degrees without noise, more than 5 degrees with noise.
#include <opencv2/geometry.hpp>
#include <cstdio>
#include <algorithm>

namespace cv { namespace p4p {
double solveScales(const Vec3d objectPoints[4], const Vec3d rays[4], double scales[4]);
void refineScales(const Vec3d objectPoints[4], const Vec3d rays[4], double scales[4], int iterations);
void poseFromScales(const Vec3d objectPoints[4], const Vec3d rays[4], const double scales[4], Matx33d& R, Vec3d& t);
}}
using namespace cv;

static double rotErr(const Matx33d& A, const Vec3d& b)
{
    Matx33d B; Rodrigues(b, B); Matx33d M = A.t() * B;
    double c = (M(0, 0) + M(1, 1) + M(2, 2) - 1) / 2;
    return std::acos(std::max(-1., std::min(1., c))) * 180 / CV_PI;
}

int main()
{
    const int stepsList[] = { 0, 1, 2, 3, 5, 10 };
    const Matx33d K(800, 0, 320, 0, 800, 240, 0, 0, 1), Kinv = K.inv();
    for (double noise : { 0.0, 0.5, 2.0 })
        for (int kind = 0; kind < 2; kind++)
        {
            printf("%-8s noise %.1f px:", kind ? "general" : "coplanar", noise);
            for (int steps : stepsList)
            {
                RNG rng(0x2bad);   // same scenes for every step count
                int bad = 0, n = 0; double sum = 0;
                for (int it = 0; it < 2000; it++)
                {
                    std::vector<Point3d> Pv(4);
                    if (kind == 0) for (auto& X : Pv) { double a = rng.uniform(0., 2 * CV_PI); X = Point3d(std::cos(a), std::sin(a), 0); }
                    else for (auto& X : Pv) X = Point3d(rng.uniform(-1., 1.), rng.uniform(-1., 1.), rng.uniform(-1., 1.));
                    Vec3d axis(rng.gaussian(1), rng.gaussian(1), rng.gaussian(1));
                    Vec3d rgt = axis * (rng.uniform(0.0, CV_PI) / norm(axis));
                    Vec3d tgt(rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5), rng.uniform(4.0, 8.0));
                    std::vector<Point2d> p; projectPoints(Pv, rgt, tgt, K, noArray(), p);
                    for (auto& x : p) x += Point2d(rng.gaussian(noise + 1e-300), rng.gaussian(noise + 1e-300));
                    Vec3d P[4], q[4]; double l[4];
                    for (int i = 0; i < 4; i++) { P[i] = Vec3d(Pv[i].x, Pv[i].y, Pv[i].z); q[i] = Kinv * Vec3d(p[i].x, p[i].y, 1); }
                    if (!(p4p::solveScales(P, q, l) < 0.1)) continue;   // same acceptance for every step count
                    n++;
                    if (steps) p4p::refineScales(P, q, l, steps);
                    Matx33d R; Vec3d t; p4p::poseFromScales(P, q, l, R, t);
                    const double r = rotErr(R, rgt);
                    sum += std::min(r, 180.0); bad += r > (noise == 0 ? 1e-3 : 5.0);
                }
                printf(" | %2d: mean %.3f deg, bad %3d/%d", steps, sum / n, bad, n);
            }
            printf("\n");
        }
}
