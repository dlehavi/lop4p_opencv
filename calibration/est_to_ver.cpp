// Timing behind USAC's model_est_to_ver_time for LOP4P: the time of one estimation (rejected and
// accepted samples separately) relative to the time of checking one point against a model.
// Links the solver's object files directly (cv::p4p is internal to the geometry module).
#include <opencv2/geometry.hpp>
#include <chrono>
#include <cstdio>
#include <vector>

namespace cv { namespace p4p {
double solveScales(const Vec3d objectPoints[4], const Vec3d rays[4], double scales[4]);
void refineScales(const Vec3d objectPoints[4], const Vec3d rays[4], double scales[4], int iterations);
void poseFromScales(const Vec3d objectPoints[4], const Vec3d rays[4], const double scales[4], Matx33d& R, Vec3d& t);
}}
using namespace cv;
using Clock = std::chrono::steady_clock;

int main()
{
    RNG rng(99);
    const Matx33d K(800, 0, 320, 0, 800, 240, 0, 0, 1);
    const int S = 4096;
    std::vector<Vec3d> X(4 * S), Q(4 * S), Qbad(4 * S);
    for (int s = 0; s < S; s++)
    {
        Vec3d axis(rng.gaussian(1), rng.gaussian(1), rng.gaussian(1));
        Matx33d R; Rodrigues(axis * (rng.uniform(0.0, CV_PI) / norm(axis)), R);
        Vec3d t(0.2, -0.1, 6);
        for (int i = 0; i < 4; i++)
        {
            X[4 * s + i] = Vec3d(rng.uniform(-1., 1.), rng.uniform(-1., 1.), rng.uniform(-1., 1.));
            Vec3d c = R * X[4 * s + i] + t;
            Q[4 * s + i] = c / norm(c);
            Qbad[4 * s + i] = Q[4 * s + i];
        }
        Vec3d r(rng.uniform(-0.4, 0.4), rng.uniform(-0.3, 0.3), 1);   // one wrong ray
        Qbad[4 * s + 1] = r / norm(r);
    }
    double sink = 0, scales[4];
    auto timeIt = [&](auto body) {
        double best = 1e9;
        for (int rep = 0; rep < 7; rep++)
        {
            auto t0 = Clock::now();
            for (int s = 0; s < S; s++) body(s);
            best = std::min(best, std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / S);
        }
        return best;
    };
    const double tScales = timeIt([&](int s) { sink += p4p::solveScales(&X[4 * s], &Q[4 * s], scales); });
    const double tReject = timeIt([&](int s) { sink += p4p::solveScales(&X[4 * s], &Qbad[4 * s], scales); });
    const double tAccept = timeIt([&](int s) {
        sink += p4p::solveScales(&X[4 * s], &Q[4 * s], scales);
        p4p::refineScales(&X[4 * s], &Q[4 * s], scales, 3);
        Matx33d R; Vec3d t;
        p4p::poseFromScales(&X[4 * s], &Q[4 * s], scales, R, t);
        Matx34d P; hconcat(K * R, K * t, P);
        std::vector<Mat> models; models.emplace_back(P);   // as in the USAC solver
        sink += models[0].at<double>(0, 0);
    });
    double scl[4][4];
    const double tRefine = timeIt([&](int s) { double sc[4] = { 6, 6, 6, 6 }; p4p::refineScales(&X[4 * s], &Q[4 * s], sc, 3); sink += sc[0]; });
    const double tPose = timeIt([&](int s) { double sc[4] = { 6, 6, 6, 6 }; Matx33d R; Vec3d t; p4p::poseFromScales(&X[4 * s], &Q[4 * s], sc, R, t); sink += R(0, 0); });
    const double tModel = timeIt([&](int s) { Matx33d R = Matx33d::eye(); Vec3d t(1, 2, 3); Matx34d P; hconcat(K * R, K * t, P);
                                              std::vector<Mat> models; models.emplace_back(P); sink += models[0].at<double>(0, 0) + s; });
    const double tSVD = timeIt([&](int s) { Matx33d H(1, 2, 3, 4, 5, 6, 7, 8, 9 + s * 1e-6), U, Vt; Vec3d w; SVD::compute(H, w, U, Vt); sink += w[0]; });
    (void)scl;
    printf("breakdown: 3 refinement steps %.0f ns, pose (Kabsch) %.0f ns of which SVD %.0f ns, model matrix + Mat %.0f ns\n", tRefine, tPose, tSVD, tModel);
    // verification of one point: USAC's ReprojectionErrorPmatrix::getError (float arithmetic)
    const int N = 1 << 16;
    std::vector<float> pts(5 * N);
    for (auto& v : pts) v = (float)rng.uniform(-1., 1.);
    const float p[12] = { 800, 0, 320, 100, 0, 800, 240, 50, 0, 0, 1, 6 };
    double tVerify = 1e9;
    for (int rep = 0; rep < 7; rep++)
    {
        float acc = 0;
        auto t0 = Clock::now();
        for (int i = 0; i < N; i++)
        {
            const float* q = &pts[5 * i];
            const float depth = 1 / (p[8] * q[2] + p[9] * q[3] + p[10] * q[4] + p[11]);
            const float du = q[0] - (p[0] * q[2] + p[1] * q[3] + p[2] * q[4] + p[3]) * depth;
            const float dv = q[1] - (p[4] * q[2] + p[5] * q[3] + p[6] * q[4] + p[7]) * depth;
            acc += du * du + dv * dv;
        }
        tVerify = std::min(tVerify, std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / N);
        sink += acc;
    }
    printf("solveScales (consistent sample): %6.1f ns\n", tScales);
    printf("rejected sample (solveScales only): %6.1f ns\n", tReject);
    printf("accepted sample (scales, 3 refinement steps, pose, model matrix): %6.1f ns\n", tAccept);
    printf("checking one point against a model: %6.2f ns\n", tVerify);
    printf("ratio accepted/verify: %.0f   rejected/verify: %.0f   [%g]\n", tAccept / tVerify, tReject / tVerify, sink > 0 ? 0. : 1.);
}
