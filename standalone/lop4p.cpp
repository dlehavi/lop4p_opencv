// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Four-point pose solver of Lehavi and Osserman (IJCV 134, 133 (2026); arXiv:2501.13058).
//
// Outline for one configuration:
//  1. Coordinates that do not depend on the pose: the squared distances between the 3D points and
//     the dot products between the rays (section 4 of the paper).
//  2. Four sets of input for one formula, Q0 of the paper (Appendix B):
//       sets 0, 1, 2: point 3 on the optical axis, points 0, 1, 2 relabeled cyclically, so that set
//                     i yields z_i^2 (this is how the paper defines Q1 and Q2);
//       set 3:        point 0 on the optical axis and point 3 in the slot of point 0. The root is
//                     the squared depth of point 3 along the ray of point 0; multiplying it by b0
//                     gives z_3^2 in the frame of sets 0-2.
//     So the paper's separate formula Q3 is not needed.
//  3. The coefficients of Q0 (generated straight-line code, 303 nodes) for the four sets, then both
//     roots of the four quadratics.
//  4. Choice among the 16 root combinations by the error in the six distance equations (3) of the
//     paper, and conversion to scales along the input rays (Proposition 4.3).
//
// solveScales puts the four sets of ONE configuration into four SIMD lanes and evaluates the formula
// once; steps 1, 2 and 4 are plain C++.
// solveScalesBatch puts W configurations into the W lanes of a register and evaluates the formula
// four times, once per set; every step is done in the lanes, and relabeling the points costs nothing
// (it only changes which register is passed as which variable). It does the same operations in the
// same order as solveScales, so the two give identical results.
//
// Compiled with LOP4P_BATCH_SHARED_GRAPH, solveScalesBatch instead evaluates one graph that holds
// Q0, Q1, Q2 and the paper's own Q3 with shared subexpressions (1004 nodes instead of 4 * 303 = 1212).
// The paper's Q3 and the formula of set 3 above are different quadratics with the true root in
// common, so in this mode the depth of point 3 and the measure differ slightly from solveScales when
// the data are noisy (they agree for exact data).

#include "lop4p.h"
#include "lop4p_simd.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace lop4p {
namespace {

using namespace simd;

// The instruction set is the one the compiler targets. LOP4P_BATCH_PAIR makes solveScalesBatch work on
// two registers at a time (twice the lanes), which gives the processor more independent work.
#if defined(LOP4P_NO_SIMD)   // plain C++ on any machine; also what an unsupported machine gets
typedef VN<1> BatchBase;
typedef VN<4> FourLanes;
const char* const kSimdBase = "plain C++";
#elif defined(__AVX512F__)
typedef V8 BatchBase;
typedef V4 FourLanes;
const char* const kSimdBase = "AVX-512";
#elif defined(__AVX2__)
typedef V4 BatchBase;
typedef V4 FourLanes;
const char* const kSimdBase = "AVX2";
#elif defined(__SSE2__) || defined(_M_X64)
typedef V2 BatchBase;
typedef Pair<V2> FourLanes;
const char* const kSimdBase = "SSE2";
#elif defined(LOP4P_HAVE_NEON)
typedef V2 BatchBase;
typedef Pair<V2> FourLanes;
const char* const kSimdBase = "NEON";
#else
typedef VN<1> BatchBase;
typedef VN<4> FourLanes;
const char* const kSimdBase = "plain C++";
#endif
#ifdef LOP4P_BATCH_PAIR
typedef Pair<BatchBase> BatchVec;
#else
typedef BatchBase BatchVec;
#endif
const char* const kSimdName = kSimdBase;

// The generated code, for any of the vector types.
template <class Lanes> struct Coeffs
{
    static Lanes p4p_add(const Lanes& a, const Lanes& b) { return add(a, b); }
    static Lanes p4p_sub(const Lanes& a, const Lanes& b) { return sub(a, b); }
    static Lanes p4p_mul(const Lanes& a, const Lanes& b) { return mul(a, b); }
    static Lanes p4p_neg(const Lanes& a) { return neg(a); }
    static Lanes p4p_mad(const Lanes& a, const Lanes& b, const Lanes& c) { return mad(a, b, c); }
    static Lanes p4p_splat(double k) { return Lanes::splat(k); }
    // p4pEvalQ0Coeffs(in, x0, x1, x2): the coefficients of Q0
#include "lop4p_q0_coeffs.inl"
#ifdef LOP4P_BATCH_SHARED_GRAPH
    // p4pEvalAllCoeffs(in, out): the coefficients of Q0, Q1, Q2 and the paper's Q3 in one graph
#include "lop4p_all_coeffs.inl"
#endif
};

const double kInf = std::numeric_limits<double>::infinity();
const double kNaN = std::numeric_limits<double>::quiet_NaN();
// Object points closer than this fraction of the object's size count as coincident (squared).
// 1e-6 of the size is above the rounding of single precision input.
const double kTol2 = 1e-12;

inline double dot3(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline void sub3(const double a[3], const double b[3], double r[3]) { r[0] = a[0] - b[0]; r[1] = a[1] - b[1]; r[2] = a[2] - b[2]; }
inline void cross3(const double a[3], const double b[3], double r[3])
{
    r[0] = a[1] * b[2] - a[2] * b[1];
    r[1] = a[2] * b[0] - a[0] * b[2];
    r[2] = a[0] * b[1] - a[1] * b[0];
}

template <class V> inline V dot(const V a[3], const V b[3]) { return add(add(mul(a[0], b[0]), mul(a[1], b[1])), mul(a[2], b[2])); }

// ---------------------------------------------------------------------------------------------
// Many configurations: lane = configuration. Without LOP4P_BATCH_SHARED_GRAPH every operation is
// the one solveScales does, in the same order, so the two give identical results (as long as the
// compiler does not, on its own, fuse a multiplication with an addition in one of them: compile
// with -ffp-contract=off, see README.md).
// `in` holds 24 rows, `stride` doubles apart: coordinate c of object point i in row 3 i + c, of ray
// i in row 12 + 3 i + c. Writes 4 rows of scales and 1 of the measure, with the same stride.
template <class V>
void solveBlock(const double* in, std::size_t stride, double* scalesOut, double* measureOut)
{
    typedef typename V::Mask Mask;
    enum { W = V::W };
    const V zero = V::splat(0.0), one = V::splat(1.0), two = V::splat(2.0);

    V P[4][3], q[4][3];
    for (int i = 0; i < 4; i++)
        for (int c = 0; c < 3; c++)
        {
            P[i][c] = V::load(in + (3 * i + c) * stride);
            q[i][c] = V::load(in + (12 + 3 * i + c) * stride);
        }

    // 1. Dot products of the rays and squared distances of the 3D points.
    V G[4][4], D[4][4], e[4][3];   // e[i] = P[i] - P[0]
    for (int i = 0; i < 4; i++)
        for (int j = i; j < 4; j++)
            G[i][j] = G[j][i] = dot(q[i], q[j]);
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
        {
            V f[3];
            for (int c = 0; c < 3; c++)
                f[c] = sub(P[i][c], P[j][c]);
            if (i == 0)
                for (int c = 0; c < 3; c++)
                    e[j][c] = neg(f[c]);
            D[i][j] = D[j][i] = dot(f, f);
        }

    // Degenerate object points (see solveScales).
    V maxD = zero, minD = V::splat(kInf);
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
        {
            maxD = select(lt(maxD, D[i][j]), D[i][j], maxD);
            minD = select(lt(D[i][j], minD), D[i][j], minD);
        }
    const V tol2 = V::splat(kTol2);
    const Mask distinct = lt(mul(tol2, maxD), minD);   // false for NaN
    V cross2[3], cross3v[3];
    for (int c = 0; c < 3; c++)
    {
        const int c1 = (c + 1) % 3, c2 = (c + 2) % 3;
        cross2[c] = sub(mul(e[1][c1], e[2][c2]), mul(e[1][c2], e[2][c1]));
        cross3v[c] = sub(mul(e[1][c1], e[3][c2]), mul(e[1][c2], e[3][c1]));
    }
    const Mask collinear = mand(le(dot(cross2, cross2), mul(mul(tol2, D[0][1]), D[0][2])),
                                le(dot(cross3v, cross3v), mul(mul(tol2, D[0][1]), D[0][3])));

    // Overall scale, for conditioning: the squared edges among points 0, 1, 2 sum to 1.
    const V scale = add(add(D[0][1], D[0][2]), D[1][2]);
    const V invScale = div(one, scale);

    // 2a. Frame A: point 3 on the optical axis (section 3 of the paper), cyclic indices.
    V a[3], b[3], c[3], d[3], r3[3];
    for (int i = 0; i < 3; i++)
        r3[i] = div(one, G[i][3]);
    for (int i = 0; i < 3; i++)
    {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        a[i] = mul(D[j][k], invScale);
        c[i] = mul(D[i][3], invScale);
        b[i] = mul(mul(mul(G[i][i], G[3][3]), r3[i]), r3[i]);
        d[i] = mul(mul(mul(G[j][k], G[3][3]), r3[j]), r3[k]);
    }
    // 3. Coefficients and roots of the four quadratics: zz[root][point] = z^2, z[root][point] = z.
    V zz[2][4], z[2][4];
    const V half = V::splat(0.5), minusOne = V::splat(-1.0);
#ifdef LOP4P_BATCH_SHARED_GRAPH
    V coeffs[4][3];
    {
        const V x[12] = { a[0], a[1], a[2], c[0], c[1], c[2], b[0], b[1], b[2], d[0], d[1], d[2] };
        Coeffs<V>::p4pEvalAllCoeffs(x, coeffs);
    }
#else
    // 2b. Frame B: point 0 on the optical axis; slots 0, 1, 2 hold points 3, 1, 2.
    V aB[3], bB[3], cB[3], dB[3], r0[4];
    for (int i = 1; i < 4; i++)
        r0[i] = div(one, G[i][0]);
    {
        const int s[3] = { 3, 1, 2 };
        for (int k = 0; k < 3; k++)
        {
            const int u = s[k], v = s[(k + 1) % 3], w = s[(k + 2) % 3];
            aB[k] = mul(D[v][w], invScale);
            cB[k] = mul(D[u][0], invScale);
            bB[k] = mul(mul(mul(G[u][u], G[0][0]), r0[u]), r0[u]);
            dB[k] = mul(mul(mul(G[v][w], G[0][0]), r0[v]), r0[w]);
        }
    }
#endif
    for (int set = 0; set < 4; set++)
    {
        V q0, q1, q2;
#ifdef LOP4P_BATCH_SHARED_GRAPH
        q0 = coeffs[set][0]; q1 = coeffs[set][1]; q2 = coeffs[set][2];
        const bool toFrameA = false;   // the paper's Q3 is already a quadratic in z_3^2 of frame A
#else
        V x[12];
        for (int k = 0; k < 3; k++)
        {
            const int o = (set + k) % 3;
            x[k] = set < 3 ? a[o] : aB[k];
            x[3 + k] = set < 3 ? c[o] : cB[k];
            x[6 + k] = set < 3 ? b[o] : bB[k];
            x[9 + k] = set < 3 ? d[o] : dB[k];
        }
        Coeffs<V>::p4pEvalQ0Coeffs(x, q0, q1, q2);
        const bool toFrameA = set == 3;
#endif
        const V inv2 = div(one, q2);
        const V halfLinear = mul(mul(q1, inv2), half);
        const V delta = vsqrt(clampNegative(sub(mul(halfLinear, halfLinear), mul(q0, inv2))));
        V root0 = clampNegative(sub(delta, halfLinear));
        V root1 = clampNegative(neg(add(halfLinear, delta)));
        if (toFrameA)
        {
            root0 = mul(root0, b[0]);
            root1 = mul(root1, b[0]);
        }
        const V sign = set < 3 ? select(lt(zero, G[set][3]), one, minusOne) : one;
        zz[0][set] = root0;
        zz[1][set] = root1;
        z[0][set] = mul(vsqrt(root0), sign);
        z[1][set] = mul(vsqrt(root1), sign);
    }

    // 4. Error of each of the six equations (3) for each pair of root choices it involves:
    //      a_i = b_j z_j^2 + b_k z_k^2 - 2 d_i z_j z_k,   c_i = z_3^2 + b_i z_i^2 - 2 z_i z_3.
    V bz[2][3], eA[3][2][2], eC[3][2][2];
    for (int s = 0; s < 2; s++)
        for (int i = 0; i < 3; i++)
            bz[s][i] = mul(b[i], zz[s][i]);
    for (int i = 0; i < 3; i++)
    {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        const V d2 = mul(two, d[i]);
        for (int s = 0; s < 2; s++)
            for (int t = 0; t < 2; t++)
            {
                eA[i][s][t] = vabs(sub(sub(add(bz[s][j], bz[t][k]), a[i]), mul(mul(d2, z[s][j]), z[t][k])));
                eC[i][s][t] = vabs(sub(sub(add(zz[t][3], bz[s][i]), c[i]), mul(mul(two, z[s][i]), z[t][3])));
            }
    }
    V best = V::splat(kInf), chosen[4];
    for (int i = 0; i < 4; i++)
        chosen[i] = V::splat(kNaN);
    for (int choice = 0; choice < 16; choice++)   // bit i: which root for point i
    {
        const int s0 = choice & 1, s1 = (choice >> 1) & 1, s2 = (choice >> 2) & 1, s3 = choice >> 3;
        const V err = add(add(add(add(add(eA[0][s1][s2], eC[0][s0][s3]), eA[1][s2][s0]), eC[1][s1][s3]), eA[2][s0][s1]), eC[2][s2][s3]);
        const Mask better = lt(err, best);   // false for NaN
        best = select(better, err, best);
        chosen[0] = select(better, z[s0][0], chosen[0]);
        chosen[1] = select(better, z[s1][1], chosen[1]);
        chosen[2] = select(better, z[s2][2], chosen[2]);
        chosen[3] = select(better, z[s3][3], chosen[3]);
    }

    // Scales along the input rays (Proposition 4.3), undoing the normalization of distances.
    const V norm3 = vsqrt(G[3][3]), sqrtScale = vsqrt(scale);
    const V inf = V::splat(kInf), nan = V::splat(kNaN);
    const Mask found = lt(best, inf);
    V m = select(found, div(best, add(add(add(one, c[0]), c[1]), c[2])), inf);
    m = select(distinct, m, inf);
    m = select(collinear, inf, m);
    m.store(measureOut);
    for (int i = 0; i < 4; i++)
    {
        V s = i < 3 ? mul(mul(mul(chosen[i], sqrtScale), norm3), r3[i]) : div(mul(chosen[3], sqrtScale), norm3);
        s = select(found, s, nan);
        s = select(distinct, s, nan);
        s = select(collinear, nan, s);
        s.store(scalesOut + i * stride);
    }
}

// 4 x 4 symmetric positive definite system by Cholesky's method. False when not positive definite.
bool solveCholesky4(double A[4][4], double rhs[4])
{
    for (int i = 0; i < 4; i++)
    {
        for (int j = 0; j < i; j++)
        {
            double s = A[i][j];
            for (int k = 0; k < j; k++)
                s -= A[i][k] * A[j][k];
            A[i][j] = s * A[j][j];   // A[j][j] holds 1 / L[j][j]
        }
        double s = A[i][i];
        for (int k = 0; k < i; k++)
            s -= A[i][k] * A[i][k];
        if (!(s > std::numeric_limits<double>::epsilon()))
            return false;
        A[i][i] = 1.0 / std::sqrt(s);
    }
    for (int i = 0; i < 4; i++)
    {
        double s = rhs[i];
        for (int k = 0; k < i; k++)
            s -= A[i][k] * rhs[k];
        rhs[i] = s * A[i][i];
    }
    for (int i = 3; i >= 0; i--)
    {
        double s = rhs[i];
        for (int k = i + 1; k < 4; k++)
            s -= A[k][i] * rhs[k];
        rhs[i] = s * A[i][i];
    }
    return true;
}

// Eigenvectors of a symmetric 4 x 4 matrix by Jacobi rotations. A becomes diagonal (the
// eigenvalues); the columns of E are the eigenvectors.
void jacobiEigen4(double A[4][4], double E[4][4])
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            E[i][j] = i == j;
    for (int sweep = 0; sweep < 50; sweep++)
    {
        double off = 0, diag = 0;
        for (int i = 0; i < 4; i++)
        {
            diag += A[i][i] * A[i][i];
            for (int j = i + 1; j < 4; j++)
                off += A[i][j] * A[i][j];
        }
        if (!(off > 1e-32 * diag))
            break;
        for (int p = 0; p < 4; p++)
            for (int q = p + 1; q < 4; q++)
            {
                if (A[p][q] == 0)
                    continue;
                const double theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < 4; k++)
                {
                    const double akp = A[k][p], akq = A[k][q];
                    A[k][p] = c * akp - s * akq;
                    A[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 4; k++)
                {
                    const double apk = A[p][k], aqk = A[q][k];
                    A[p][k] = c * apk - s * aqk;
                    A[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 4; k++)
                {
                    const double ekp = E[k][p], ekq = E[k][q];
                    E[k][p] = c * ekp - s * ekq;
                    E[k][q] = s * ekp + c * ekq;
                }
            }
    }
}

} // namespace

int batchWidth() { return BatchVec::W; }
const char* simdName() { return kSimdName; }

double solveScales(const double P[4][3], const double q[4][3], double scales[4])
{
    // 1. Dot products of the rays and squared distances of the 3D points.
    double G[4][4], D[4][4];
    for (int i = 0; i < 4; i++)
    {
        D[i][i] = 0;
        for (int j = i; j < 4; j++)
            G[i][j] = G[j][i] = dot3(q[i], q[j]);
        for (int j = i + 1; j < 4; j++)
        {
            double e[3];
            sub3(P[i], P[j], e);
            D[i][j] = D[j][i] = dot3(e, e);
        }
    }
    // Degenerate object points have no solution: two points that coincide (three points allow up
    // to four poses), or all four on one line (the rotation about the line is not determined).
    {
        double maxD = 0, minD = kInf;
        for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++)
            {
                maxD = std::max(maxD, D[i][j]);
                minD = std::min(minD, D[i][j]);
            }
        bool degenerate = !(minD > kTol2 * maxD);   // also true for NaN
        if (!degenerate)
        {
            double e1[3], e2[3], e3[3], c2[3], c3[3];
            sub3(P[1], P[0], e1);
            sub3(P[2], P[0], e2);
            sub3(P[3], P[0], e3);
            cross3(e1, e2, c2);
            cross3(e1, e3, c3);
            degenerate = dot3(c2, c2) <= kTol2 * D[0][1] * D[0][2] && dot3(c3, c3) <= kTol2 * D[0][1] * D[0][3];
        }
        if (degenerate)
        {
            for (int i = 0; i < 4; i++)
                scales[i] = kNaN;
            return kInf;
        }
    }

    // Overall scale, for conditioning: the squared edges among points 0, 1, 2 sum to 1.
    const double scale = D[0][1] + D[0][2] + D[1][2];
    const double invScale = 1.0 / scale;

    // 2a. Frame A: point 3 on the optical axis (section 3 of the paper), cyclic indices.
    double a[3], b[3], c[3], d[3], r3[3];
    for (int i = 0; i < 3; i++)
        r3[i] = 1.0 / G[i][3];
    for (int i = 0; i < 3; i++)
    {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        a[i] = D[j][k] * invScale;
        c[i] = D[i][3] * invScale;
        b[i] = G[i][i] * G[3][3] * r3[i] * r3[i];
        d[i] = G[j][k] * G[3][3] * r3[j] * r3[k];
    }

    // 2b. Frame B: point 0 on the optical axis; slots 0, 1, 2 hold points 3, 1, 2.
    double aB[3], bB[3], cB[3], dB[3], r0[4];
    for (int i = 1; i < 4; i++)
        r0[i] = 1.0 / G[i][0];
    {
        const int s[3] = { 3, 1, 2 };
        for (int k = 0; k < 3; k++)
        {
            const int u = s[k], v = s[(k + 1) % 3], w = s[(k + 2) % 3];
            aB[k] = D[v][w] * invScale;
            cB[k] = D[u][0] * invScale;
            bB[k] = G[u][u] * G[0][0] * r0[u] * r0[u];
            dB[k] = G[v][w] * G[0][0] * r0[v] * r0[w];
        }
    }

    // Lane-major input: in[variable][lane], with variables a0..2 c0..2 b0..2 d0..2.
    double in[12][4];
    for (int lane = 0; lane < 3; lane++)
        for (int k = 0; k < 3; k++)
        {
            const int o = (lane + k) % 3;
            in[k][lane] = a[o]; in[3 + k][lane] = c[o]; in[6 + k][lane] = b[o]; in[9 + k][lane] = d[o];
        }
    for (int k = 0; k < 3; k++)
    {
        in[k][3] = aB[k]; in[3 + k][3] = cB[k]; in[6 + k][3] = bB[k]; in[9 + k][3] = dB[k];
    }

    // 3. Coefficients and roots of the four quadratics, in all four lanes at once.
    typedef FourLanes L;
    L x[12];
    for (int v = 0; v < 12; v++)
        x[v] = L::load(in[v]);
    L q0, q1, q2;
    Coeffs<L>::p4pEvalQ0Coeffs(x, q0, q1, q2);

    const double laneFactor[4] = { 1.0, 1.0, 1.0, b[0] };   // lane 3: to frame A
    const double laneSign[4] = { G[0][3] > 0 ? 1.0 : -1.0, G[1][3] > 0 ? 1.0 : -1.0, G[2][3] > 0 ? 1.0 : -1.0, 1.0 };
    const L inv2 = div(L::splat(1.0), q2);
    const L halfLinear = mul(mul(q1, inv2), L::splat(0.5));
    const L delta = vsqrt(clampNegative(sub(mul(halfLinear, halfLinear), mul(q0, inv2))));
    const L factor = L::load(laneFactor), sign = L::load(laneSign);
    const L zz0 = mul(clampNegative(sub(delta, halfLinear)), factor);
    const L zz1 = mul(clampNegative(neg(add(halfLinear, delta))), factor);
    double zz[2][4], z[2][4];   // [root][point]: z_i^2 and signed z_i, frame A
    zz0.store(zz[0]);
    zz1.store(zz[1]);
    mul(vsqrt(zz0), sign).store(z[0]);
    mul(vsqrt(zz1), sign).store(z[1]);

    // 4. Error of each of the six equations (3) for each pair of root choices it involves:
    //      a_i = b_j z_j^2 + b_k z_k^2 - 2 d_i z_j z_k,   c_i = z_3^2 + b_i z_i^2 - 2 z_i z_3.
    double eA[3][2][2], eC[3][2][2];
    for (int i = 0; i < 3; i++)
    {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        for (int s = 0; s < 2; s++)
            for (int t = 0; t < 2; t++)
            {
                eA[i][s][t] = std::fabs((b[j] * zz[s][j] + b[k] * zz[t][k] - a[i]) - 2.0 * d[i] * z[s][j] * z[t][k]);
                eC[i][s][t] = std::fabs((zz[t][3] + b[i] * zz[s][i] - c[i]) - 2.0 * z[s][i] * z[t][3]);
            }
    }
    double best = kInf;
    int bestChoice = -1;
    for (int choice = 0; choice < 16; choice++)   // bit i: which root for point i
    {
        const int s0 = choice & 1, s1 = (choice >> 1) & 1, s2 = (choice >> 2) & 1, s3 = choice >> 3;
        const double err = eA[0][s1][s2] + eC[0][s0][s3] + eA[1][s2][s0] + eC[1][s1][s3] + eA[2][s0][s1] + eC[2][s2][s3];
        if (err < best)   // false for NaN
        {
            best = err;
            bestChoice = choice;
        }
    }
    if (bestChoice < 0)
    {
        for (int i = 0; i < 4; i++)
            scales[i] = kNaN;
        return kInf;
    }

    // Scales along the input rays (Proposition 4.3), undoing the normalization of distances.
    const double norm3 = std::sqrt(G[3][3]), sqrtScale = std::sqrt(scale);
    for (int i = 0; i < 3; i++)
        scales[i] = z[(bestChoice >> i) & 1][i] * sqrtScale * norm3 * r3[i];
    scales[3] = z[bestChoice >> 3][3] * sqrtScale / norm3;
    return best / (1.0 + c[0] + c[1] + c[2]);
}

void solveScalesBatch(const double (*objectPoints)[4][3], const double (*rays)[4][3], std::size_t count,
                      double (*scales)[4], double* measures)
{
    // One register of configurations at a time: rearranged into rows that hold one coordinate of
    // each configuration, solved, and written back. (Rearranging several registers at once was
    // slower in measurement.)
    enum { W = BatchVec::W };
    double in[24][W], s[4][W], m[W];
    for (std::size_t first = 0; first < count; first += W)
    {
        for (int lane = 0; lane < W; lane++)
        {
            const std::size_t k = std::min(first + lane, count - 1);   // a last partial register repeats the final configuration
            const double* p = &objectPoints[k][0][0];
            const double* r = &rays[k][0][0];
            for (int v = 0; v < 12; v++)
            {
                in[v][lane] = p[v];
                in[12 + v][lane] = r[v];
            }
        }
        solveBlock<BatchVec>(&in[0][0], W, &s[0][0], m);
        for (int lane = 0; lane < W && first + lane < count; lane++)
        {
            measures[first + lane] = m[lane];
            for (int i = 0; i < 4; i++)
                scales[first + lane][i] = s[i][lane];
        }
    }
}

double meanSquaredRayDistance(const double rays[4][3])
{
    double u[4][3];
    for (int i = 0; i < 4; i++)
    {
        const double inv = 1.0 / std::sqrt(dot3(rays[i], rays[i]));
        for (int c = 0; c < 3; c++)
            u[i][c] = rays[i][c] * inv;
    }
    double s2 = 0;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            s2 += 2 - 2 * dot3(u[i], u[j]);   // |u_i - u_j|^2 for unit vectors
    return s2 / 6;
}

void refineScales(const double P[4][3], const double q[4][3], double scales[4], int iterations)
{
    for (int iter = 0; iter < iterations; iter++)
    {
        // residual of pair (i, j): |s_i q_i - s_j q_j|^2 - |P_i - P_j|^2; normal equations J^T J step = J^T r
        double JtJ[4][4] = {}, Jtr[4] = {};
        for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++)
            {
                double e[3], dP[3];
                for (int c = 0; c < 3; c++)
                    e[c] = q[i][c] * scales[i] - q[j][c] * scales[j];
                sub3(P[i], P[j], dP);
                const double r = dot3(e, e) - dot3(dP, dP);
                const double ji = 2 * dot3(e, q[i]), jj = -2 * dot3(e, q[j]);
                JtJ[i][i] += ji * ji;
                JtJ[j][j] += jj * jj;
                JtJ[i][j] += ji * jj;
                JtJ[j][i] += ji * jj;
                Jtr[i] += ji * r;
                Jtr[j] += jj * r;
            }
        if (!solveCholesky4(JtJ, Jtr))
            return;
        double next[4];
        for (int i = 0; i < 4; i++)
        {
            next[i] = scales[i] - Jtr[i];
            if (!std::isfinite(next[i]))
                return;
        }
        for (int i = 0; i < 4; i++)
            scales[i] = next[i];
    }
}

void poseFromScales(const double P[4][3], const double q[4][3], const double scales[4], double R[3][3], double t[3])
{
    double B[4][3], ca[3] = { 0, 0, 0 }, cb[3] = { 0, 0, 0 };
    for (int i = 0; i < 4; i++)
        for (int c = 0; c < 3; c++)
        {
            B[i][c] = q[i][c] * scales[i];
            ca[c] += 0.25 * P[i][c];
            cb[c] += 0.25 * B[i][c];
        }
    double S[3][3] = {};   // S[u][v] = sum (P - ca)_u (B - cb)_v
    for (int i = 0; i < 4; i++)
        for (int u = 0; u < 3; u++)
            for (int v = 0; v < 3; v++)
                S[u][v] += (P[i][u] - ca[u]) * (B[i][v] - cb[v]);
    // Horn (1987): the rotation is the unit quaternion (w, x, y, z) that is the eigenvector of the
    // largest eigenvalue of this matrix.
    double N[4][4] = {
        { S[0][0] + S[1][1] + S[2][2], S[1][2] - S[2][1], S[2][0] - S[0][2], S[0][1] - S[1][0] },
        { S[1][2] - S[2][1], S[0][0] - S[1][1] - S[2][2], S[0][1] + S[1][0], S[2][0] + S[0][2] },
        { S[2][0] - S[0][2], S[0][1] + S[1][0], -S[0][0] + S[1][1] - S[2][2], S[1][2] + S[2][1] },
        { S[0][1] - S[1][0], S[2][0] + S[0][2], S[1][2] + S[2][1], -S[0][0] - S[1][1] + S[2][2] } };
    double E[4][4];
    jacobiEigen4(N, E);
    int top = 0;
    for (int i = 1; i < 4; i++)
        if (N[i][i] > N[top][top])
            top = i;
    const double w = E[0][top], x = E[1][top], y = E[2][top], z = E[3][top];
    const double n = 1.0 / (w * w + x * x + y * y + z * z);
    R[0][0] = (w * w + x * x - y * y - z * z) * n; R[0][1] = 2 * (x * y - w * z) * n; R[0][2] = 2 * (x * z + w * y) * n;
    R[1][0] = 2 * (x * y + w * z) * n; R[1][1] = (w * w - x * x + y * y - z * z) * n; R[1][2] = 2 * (y * z - w * x) * n;
    R[2][0] = 2 * (x * z - w * y) * n; R[2][1] = 2 * (y * z + w * x) * n; R[2][2] = (w * w - x * x - y * y + z * z) * n;
    for (int u = 0; u < 3; u++)
        t[u] = cb[u] - dot3(R[u], ca);
}

double solvePose(const double objectPoints[4][3], const double imagePoints[4][2],
                 double fx, double fy, double cx, double cy, double R[3][3], double t[3], double scalesOut[4])
{
    double rays[4][3], scales[4];
    for (int i = 0; i < 4; i++)
    {
        rays[i][0] = (imagePoints[i][0] - cx) / fx;
        rays[i][1] = (imagePoints[i][1] - cy) / fy;
        rays[i][2] = 1.0;
    }
    const double m = solveScales(objectPoints, rays, scales);
    if (!std::isfinite(m))
        return kInf;
    const double measure = m * meanSquaredRayDistance(rays) * 0.5 * (fx + fy);
    refineScales(objectPoints, rays, scales);
    poseFromScales(objectPoints, rays, scales, R, t);
    if (scalesOut)
        for (int i = 0; i < 4; i++)
            scalesOut[i] = scales[i];
    return measure;
}

} // namespace lop4p
