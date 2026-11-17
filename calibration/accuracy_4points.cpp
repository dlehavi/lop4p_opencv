// Accuracy of a single solve on 4 points, through the public interface (solvePnP), for the 4-point
// methods. Every method gets the same points. One line per (shape, distance, noise, method):
//   share of trials without a pose, then median / mean / 95th percentile of the rotation error
//   (degrees) and of the translation error (percent of the true distance), over the trials with a pose.
// Scenes: 4 points drawn from one of the shapes of scenes.hpp (cube, square, two lines, two planes;
// for two lines and two planes each point is on one of the two at random, and a new shape is drawn
// for each sample), random rotation, camera f = 800 px at the given distance range, Gaussian image
// noise. IPPE is run on the square only, where all samples are coplanar.
// Two more lines per setting use the measure that solveLOP4P returns: "LOP4P*" is LOP4P on the
// samples whose measure is at most 9 sigma (the rule of solvePnPRansac with an inlier threshold of
// 3 sigma), and "P3P*" is P3P on the same samples. Their "no pose" column is the share of samples
// the rule drops.
// For all shapes but the square a last line counts, over the samples that are not coplanar, the LOP4P poses that are more than 10 degrees off, and how
// many of them come from a mirror-image solution: the four points reconstructed from the returned
// depths have the opposite handedness to the object points.
// Usage: accuracy_4points [trials = 20000]
#include <opencv2/geometry.hpp>
#include "scenes.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace cv;

static double rotErrDeg(const Mat& rv, const Vec3d& rgt)
{
    Matx33d A, B; Rodrigues(rv, A); Rodrigues(rgt, B);
    const Matx33d M = A.t() * B;
    const double c = (M(0, 0) + M(1, 1) + M(2, 2) - 1) / 2;
    return std::acos(std::max(-1.0, std::min(1.0, c))) * 180 / CV_PI;
}

struct Stats
{
    std::vector<double> rot, trans;
    int noPose = 0;
    static void print3(std::vector<double>& v)
    {
        if (v.empty()) { printf("      -       -       -"); return; }
        std::sort(v.begin(), v.end());
        double sum = 0; for (double x : v) sum += x;
        printf(" %7.3f %7.3f %7.3f", v[v.size() / 2], sum / v.size(), v[(size_t)(0.95 * (v.size() - 1))]);
    }
};

int main(int argc, char** argv)
{
    const int trials = argc > 1 ? atoi(argv[1]) : 20000;
    const Matx33d K(800, 0, 320, 0, 800, 240, 0, 0, 1);
    struct Method { const char* name; int flag; bool flatOnly; };
    const Method methods[] = { { "P3P", SOLVEPNP_P3P, false }, { "AP3P", SOLVEPNP_AP3P, false }, { "LOP4P", SOLVEPNP_LOP4P, false },
                               { "SQPNP", SOLVEPNP_SQPNP, false }, { "IPPE", SOLVEPNP_IPPE, true } };
    const int nMethods = sizeof(methods) / sizeof(methods[0]);
    printf("%-10s %-9s %-6s %-6s %8s | %23s | %23s\n", "shape", "distance", "noise", "method", "no pose", "rotation error, degrees", "translation error, %");
    printf("%-10s %-9s %-6s %-6s %8s | %7s %7s %7s | %7s %7s %7s\n", "", "", "px", "", "%", "median", "mean", "95%", "median", "mean", "95%");
    for (int kind = 0; kind < NUM_KINDS; kind++)
    for (int far = 0; far < 2; far++)
    for (double sigma : { 0.5, 2.0 })
    {
        const bool flat = kind == 1;
        RNG rng(0xacc + 16 * kind + far);   // same scenes for both noise levels
        std::vector<Stats> stats(nMethods);
        Stats keptLOP4P, keptP3P;   // samples with measure <= 9 sigma
        int gross = 0, grossMirrored = 0, solved = 0;
        for (int it = 0; it < trials; it++)
        {
            std::vector<Point3d> P(4);
            Shape shape;
            shape.draw(kind, rng);
            for (auto& X : P)
                X = shape.point<double>(kind >= 2 ? rng.uniform(0, 2) : 0, rng);
            Vec3d axis(rng.gaussian(1), rng.gaussian(1), rng.gaussian(1));
            const Vec3d rgt = axis * (rng.uniform(0.0, CV_PI) / norm(axis));
            const Vec3d tgt(rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5), far ? rng.uniform(12.0, 24.0) : rng.uniform(4.0, 8.0));
            std::vector<Point2d> p;
            projectPoints(P, rgt, tgt, K, noArray(), p);
            for (auto& x : p)
                x += Point2d(rng.gaussian(sigma), rng.gaussian(sigma));
            Mat rv, tv, depths;
            const bool kept = solveLOP4P(P, p, K, noArray(), rv, tv, depths) <= 9 * sigma;
            if (!flat && !rv.empty())
            {
                // handedness: the sign of the triple product of the edges from point 0
                Vec3d B[4], O[4];
                for (int i = 0; i < 4; i++)
                {
                    B[i] = Vec3d((p[i].x - K(0, 2)) / K(0, 0), (p[i].y - K(1, 2)) / K(1, 1), 1) * depths.at<double>(i);
                    O[i] = Vec3d(P[i].x, P[i].y, P[i].z);
                }
                const double hB = (B[1] - B[0]).dot((B[2] - B[0]).cross(B[3] - B[0])), hO = (O[1] - O[0]).dot((O[2] - O[0]).cross(O[3] - O[0]));
                const bool coplanar = std::abs(hO) < 1e-6;   // three points on one line, for two lines
                solved += !coplanar;
                if (!coplanar && rotErrDeg(rv, rgt) > 10)
                {
                    gross++;
                    grossMirrored += hB * hO < 0;
                }
            }
            if (!kept) { keptLOP4P.noPose++; keptP3P.noPose++; }
            for (int m = 0; m < nMethods; m++)
            {
                if (methods[m].flatOnly && !flat)
                    continue;
                Mat rvec, tvec;
                bool ok = false;
                try { ok = solvePnP(P, p, K, noArray(), rvec, tvec, false, methods[m].flag); } catch (const cv::Exception&) { ok = false; }
                if (!ok || rvec.empty() || !checkRange(rvec) || !checkRange(tvec))
                {
                    stats[m].noPose++;
                    continue;
                }
                const double eR = rotErrDeg(rvec, rgt), eT = 100 * norm(Vec3d(tvec) - tgt) / norm(tgt);
                stats[m].rot.push_back(eR);
                stats[m].trans.push_back(eT);
                Stats* k = !kept ? nullptr : methods[m].flag == SOLVEPNP_LOP4P ? &keptLOP4P : methods[m].flag == SOLVEPNP_P3P ? &keptP3P : nullptr;
                if (k) { k->rot.push_back(eR); k->trans.push_back(eT); }
            }
        }
        for (int m = 0; m < nMethods; m++)
        {
            if (methods[m].flatOnly && !flat)
                continue;
            printf("%-10s %-9s %-6.1f %-6s %8.2f |", KIND_NAMES[kind], far ? "12-24" : "4-8", sigma, methods[m].name, 100.0 * stats[m].noPose / trials);
            Stats::print3(stats[m].rot);
            printf(" |");
            Stats::print3(stats[m].trans);
            printf("\n");
        }
        for (Stats* k : { &keptLOP4P, &keptP3P })
        {
            printf("%-10s %-9s %-6.1f %-6s %8.2f |", KIND_NAMES[kind], far ? "12-24" : "4-8", sigma, k == &keptLOP4P ? "LOP4P*" : "P3P*", 100.0 * k->noPose / trials);
            Stats::print3(k->rot);
            printf(" |");
            Stats::print3(k->trans);
            printf("\n");
        }
        if (!flat)
            printf("           LOP4P poses more than 10 degrees off, of the samples that are not coplanar: %d of %d (%.1f%%); from a mirror-image solution: %d (%.0f%% of them)\n",
                   gross, solved, 100.0 * gross / solved, grossMirrored, gross ? 100.0 * grossMirrored / gross : 0.0);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
