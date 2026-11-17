// Single-sample statistics of the LOP4P consistency measure.
// For each camera / distance / noise / shape (scenes.hpp), draws correct samples (4 true matches with
// image noise) and wrong samples (one image point replaced by a random point in the image), and
// writes one CSV line per sample:
//   kind,f,d,sigma,good,measure,spread,rot_err_deg
// measure = the value solveLOP4P returns (m * s^2 * f, in pixels; +infinity without a pose)
// spread = angular size of the 4-point sample: RMS distance between the unit rays (radians).
#include <opencv2/geometry.hpp>
#include "scenes.hpp"
#include <cstdio>
#include <cmath>

using namespace cv;

static double rotErrDeg(const Mat& rv, const Vec3d& rgt)
{
    if (rv.empty()) return 180;
    Matx33d A, B; Rodrigues(rv, A); Rodrigues(rgt, B);
    Matx33d M = A.t() * B;
    double c = (M(0, 0) + M(1, 1) + M(2, 2) - 1) / 2;
    return std::acos(std::max(-1.0, std::min(1.0, c))) * 180 / CV_PI;
}

int main(int argc, char** argv)
{
    const int N = argc > 1 ? atoi(argv[1]) : 2000;
    RNG rng(20261107);
    const double fs[] = { 400, 800, 1600, 3200 };
    const double ds[] = { 3, 6, 12, 24 };
    const double sigmas[] = { 0.25, 0.5, 1, 2 };
    printf("kind,f,d,sigma,good,measure,spread,rot_err_deg\n");
    for (int kind = 0; kind < NUM_KINDS; kind++)  // the shapes of scenes.hpp
        for (double f : fs)
            for (double d : ds)
                for (double sigma : sigmas)
                {
                    // fixed field of view (about 43 x 33 degrees), image size scales with f
                    const double cx = 0.4 * f, cy = 0.3 * f;
                    const Matx33d K(f, 0, cx, 0, f, cy, 0, 0, 1);
                    for (int good = 1; good >= 0; good--)
                        for (int it = 0; it < N; it++)
                        {
                            Shape shape;
                            shape.draw(kind, rng);
                            std::vector<Point3d> P(4);
                            for (auto& X : P)   // two lines / two planes: each point on one of them at random
                                X = shape.point<double>(kind >= 2 ? rng.uniform(0, 2) : 0, rng);
                            Vec3d axis(rng.gaussian(1), rng.gaussian(1), rng.gaussian(1));
                            Vec3d rgt = axis * (rng.uniform(0.0, CV_PI) / norm(axis));
                            Vec3d tgt(rng.uniform(-0.1, 0.1) * d, rng.uniform(-0.1, 0.1) * d, d);
                            std::vector<Point2d> p;
                            projectPoints(P, rgt, tgt, K, noArray(), p);
                            for (auto& x : p)
                                x += Point2d(rng.gaussian(sigma), rng.gaussian(sigma));
                            if (!good)
                                p[rng.uniform(0, 4)] = Point2d(rng.uniform(0., 2 * cx), rng.uniform(0., 2 * cy));
                            // angular size of the sample
                            Vec3d q[4];
                            for (int i = 0; i < 4; i++)
                            {
                                q[i] = Vec3d((p[i].x - cx) / f, (p[i].y - cy) / f, 1);
                                q[i] /= norm(q[i]);
                            }
                            double s2 = 0;
                            for (int i = 0; i < 4; i++)
                                for (int j = i + 1; j < 4; j++)
                                    s2 += norm(q[i] - q[j]) * norm(q[i] - q[j]);
                            const double spread = std::sqrt(s2 / 6);
                            Mat rvec, tvec;
                            const double m = solveLOP4P(P, p, K, noArray(), rvec, tvec);
                            printf("%d,%g,%g,%g,%d,%.6g,%.6g,%.4g\n", kind, f, d, sigma, good, m, spread,
                                   rotErrDeg(rvec, rgt));
                        }
                }
    return 0;
}
