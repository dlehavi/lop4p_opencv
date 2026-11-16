// SPDX-License-Identifier: Apache-2.0
// Copyright (C) 2026 David Lehavi and Brian Osserman

// Small vector types for lop4p.cpp. lop4p.cpp picks among them at compile time from the compiler's
// target flags (or takes the plain C++ ones when LOP4P_NO_SIMD is defined):
//   V8      8 doubles, AVX-512F                     (-mavx512f, or -march=native on such a machine)
//   V4      4 doubles, AVX2                         (-mavx2 -mfma)
//   V2      2 doubles, SSE2                         (always on x86-64)
//   V2      2 doubles, NEON                         (always on 64-bit ARM, e.g. Apple M chips)
//   VN<N>   N doubles, plain C++                    (any machine)
//   Pair<V> two vectors side by side, twice the width
// Each type has splat, load, store, and the free functions add, sub, mul, div, neg, mad (a*b+c),
// vsqrt and clampNegative (x < 0 ? 0 : x, keeping NaN as NaN, so that failures are not hidden).
// All also have vabs, lt (a < b, false for NaN), le, mand and select(mask, a, b) = mask ? a : b.

#ifndef LOP4P_SIMD_H
#define LOP4P_SIMD_H

#include <cmath>

#if defined(__AVX512F__) || defined(__AVX2__) || defined(__SSE2__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#define LOP4P_HAVE_NEON 1
#endif

namespace lop4p {
namespace simd {

// ---------------------------------------------------------------- plain C++
template <int N> struct MaskN { bool m[N]; };
template <int N> struct VN
{
    enum { W = N };
    double v[N];
    typedef MaskN<N> Mask;
    static VN splat(double k) { VN r; for (int i = 0; i < N; i++) r.v[i] = k; return r; }
    static VN load(const double* p) { VN r; for (int i = 0; i < N; i++) r.v[i] = p[i]; return r; }
    void store(double* p) const { for (int i = 0; i < N; i++) p[i] = v[i]; }
};
#define LOP4P_EACH(expr) VN<N> r; for (int i = 0; i < N; i++) r.v[i] = (expr); return r
template <int N> inline VN<N> add(const VN<N>& a, const VN<N>& b) { LOP4P_EACH(a.v[i] + b.v[i]); }
template <int N> inline VN<N> sub(const VN<N>& a, const VN<N>& b) { LOP4P_EACH(a.v[i] - b.v[i]); }
template <int N> inline VN<N> mul(const VN<N>& a, const VN<N>& b) { LOP4P_EACH(a.v[i] * b.v[i]); }
template <int N> inline VN<N> div(const VN<N>& a, const VN<N>& b) { LOP4P_EACH(a.v[i] / b.v[i]); }
template <int N> inline VN<N> neg(const VN<N>& a) { LOP4P_EACH(-a.v[i]); }
template <int N> inline VN<N> mad(const VN<N>& a, const VN<N>& b, const VN<N>& c) { LOP4P_EACH(a.v[i] * b.v[i] + c.v[i]); }
template <int N> inline VN<N> vsqrt(const VN<N>& a) { LOP4P_EACH(std::sqrt(a.v[i])); }
template <int N> inline VN<N> vabs(const VN<N>& a) { LOP4P_EACH(std::fabs(a.v[i])); }
template <int N> inline VN<N> clampNegative(const VN<N>& a) { LOP4P_EACH(a.v[i] < 0 ? 0.0 : a.v[i]); }
template <int N> inline VN<N> select(const MaskN<N>& m, const VN<N>& a, const VN<N>& b) { LOP4P_EACH(m.m[i] ? a.v[i] : b.v[i]); }
#undef LOP4P_EACH
template <int N> inline MaskN<N> lt(const VN<N>& a, const VN<N>& b) { MaskN<N> r; for (int i = 0; i < N; i++) r.m[i] = a.v[i] < b.v[i]; return r; }
template <int N> inline MaskN<N> le(const VN<N>& a, const VN<N>& b) { MaskN<N> r; for (int i = 0; i < N; i++) r.m[i] = a.v[i] <= b.v[i]; return r; }
template <int N> inline MaskN<N> mand(const MaskN<N>& a, const MaskN<N>& b) { MaskN<N> r; for (int i = 0; i < N; i++) r.m[i] = a.m[i] && b.m[i]; return r; }

// ---------------------------------------------------------------- SSE2
#if defined(__SSE2__) || defined(_M_X64)
struct V2
{
    enum { W = 2 };
    __m128d v;
    typedef __m128d Mask;
    static V2 splat(double k) { return { _mm_set1_pd(k) }; }
    static V2 load(const double* p) { return { _mm_loadu_pd(p) }; }
    void store(double* p) const { _mm_storeu_pd(p, v); }
};
inline V2 add(const V2& a, const V2& b) { return { _mm_add_pd(a.v, b.v) }; }
inline V2 sub(const V2& a, const V2& b) { return { _mm_sub_pd(a.v, b.v) }; }
inline V2 mul(const V2& a, const V2& b) { return { _mm_mul_pd(a.v, b.v) }; }
inline V2 div(const V2& a, const V2& b) { return { _mm_div_pd(a.v, b.v) }; }
inline V2 neg(const V2& a) { return { _mm_sub_pd(_mm_setzero_pd(), a.v) }; }
#ifdef __FMA__
inline V2 mad(const V2& a, const V2& b, const V2& c) { return { _mm_fmadd_pd(a.v, b.v, c.v) }; }
#else
inline V2 mad(const V2& a, const V2& b, const V2& c) { return { _mm_add_pd(_mm_mul_pd(a.v, b.v), c.v) }; }
#endif
inline V2 vsqrt(const V2& a) { return { _mm_sqrt_pd(a.v) }; }
inline V2 vabs(const V2& a) { return { _mm_andnot_pd(_mm_set1_pd(-0.0), a.v) }; }
inline __m128d lt(const V2& a, const V2& b) { return _mm_cmplt_pd(a.v, b.v); }
inline __m128d le(const V2& a, const V2& b) { return _mm_cmple_pd(a.v, b.v); }
inline V2 select(const __m128d& m, const V2& a, const V2& b) { return { _mm_or_pd(_mm_and_pd(m, a.v), _mm_andnot_pd(m, b.v)) }; }
inline __m128d mand(const __m128d& a, const __m128d& b) { return _mm_and_pd(a, b); }
inline V2 clampNegative(const V2& a) { return { _mm_andnot_pd(_mm_cmplt_pd(a.v, _mm_setzero_pd()), a.v) }; }
#endif

// ---------------------------------------------------------------- NEON (64-bit ARM)
#if defined(LOP4P_HAVE_NEON)
struct V2
{
    enum { W = 2 };
    float64x2_t v;
    typedef uint64x2_t Mask;
    static V2 splat(double k) { return { vdupq_n_f64(k) }; }
    static V2 load(const double* p) { return { vld1q_f64(p) }; }
    void store(double* p) const { vst1q_f64(p, v); }
};
inline V2 add(const V2& a, const V2& b) { return { vaddq_f64(a.v, b.v) }; }
inline V2 sub(const V2& a, const V2& b) { return { vsubq_f64(a.v, b.v) }; }
inline V2 mul(const V2& a, const V2& b) { return { vmulq_f64(a.v, b.v) }; }
inline V2 div(const V2& a, const V2& b) { return { vdivq_f64(a.v, b.v) }; }
inline V2 neg(const V2& a) { return { vnegq_f64(a.v) }; }
inline V2 mad(const V2& a, const V2& b, const V2& c) { return { vfmaq_f64(c.v, a.v, b.v) }; }   // c + a * b, fused
inline V2 vsqrt(const V2& a) { return { vsqrtq_f64(a.v) }; }
inline V2 vabs(const V2& a) { return { vabsq_f64(a.v) }; }
inline uint64x2_t lt(const V2& a, const V2& b) { return vcltq_f64(a.v, b.v); }
inline uint64x2_t le(const V2& a, const V2& b) { return vcleq_f64(a.v, b.v); }
inline V2 select(const uint64x2_t& m, const V2& a, const V2& b) { return { vbslq_f64(m, a.v, b.v) }; }
inline uint64x2_t mand(const uint64x2_t& a, const uint64x2_t& b) { return vandq_u64(a, b); }
inline V2 clampNegative(const V2& a) { const float64x2_t z = vdupq_n_f64(0.0); return { vbslq_f64(vcltq_f64(a.v, z), z, a.v) }; }
#endif

// ---------------------------------------------------------------- AVX2
#if defined(__AVX2__)
struct V4
{
    enum { W = 4 };
    __m256d v;
    typedef __m256d Mask;
    static V4 splat(double k) { return { _mm256_set1_pd(k) }; }
    static V4 load(const double* p) { return { _mm256_loadu_pd(p) }; }
    void store(double* p) const { _mm256_storeu_pd(p, v); }
};
inline V4 add(const V4& a, const V4& b) { return { _mm256_add_pd(a.v, b.v) }; }
inline V4 sub(const V4& a, const V4& b) { return { _mm256_sub_pd(a.v, b.v) }; }
inline V4 mul(const V4& a, const V4& b) { return { _mm256_mul_pd(a.v, b.v) }; }
inline V4 div(const V4& a, const V4& b) { return { _mm256_div_pd(a.v, b.v) }; }
inline V4 neg(const V4& a) { return { _mm256_sub_pd(_mm256_setzero_pd(), a.v) }; }
#ifdef __FMA__
inline V4 mad(const V4& a, const V4& b, const V4& c) { return { _mm256_fmadd_pd(a.v, b.v, c.v) }; }
#else
inline V4 mad(const V4& a, const V4& b, const V4& c) { return { _mm256_add_pd(_mm256_mul_pd(a.v, b.v), c.v) }; }
#endif
inline V4 vsqrt(const V4& a) { return { _mm256_sqrt_pd(a.v) }; }
inline V4 vabs(const V4& a) { return { _mm256_andnot_pd(_mm256_set1_pd(-0.0), a.v) }; }
inline __m256d lt(const V4& a, const V4& b) { return _mm256_cmp_pd(a.v, b.v, _CMP_LT_OQ); }
inline __m256d le(const V4& a, const V4& b) { return _mm256_cmp_pd(a.v, b.v, _CMP_LE_OQ); }
inline V4 select(const __m256d& m, const V4& a, const V4& b) { return { _mm256_blendv_pd(b.v, a.v, m) }; }
inline __m256d mand(const __m256d& a, const __m256d& b) { return _mm256_and_pd(a, b); }
inline V4 clampNegative(const V4& a) { return { _mm256_andnot_pd(_mm256_cmp_pd(a.v, _mm256_setzero_pd(), _CMP_LT_OQ), a.v) }; }
#endif

// ---------------------------------------------------------------- AVX-512
#if defined(__AVX512F__)
struct V8
{
    enum { W = 8 };
    __m512d v;
    struct Mask { __mmask8 k; };
    static V8 splat(double k) { return { _mm512_set1_pd(k) }; }
    static V8 load(const double* p) { return { _mm512_loadu_pd(p) }; }
    void store(double* p) const { _mm512_storeu_pd(p, v); }
};
inline V8 add(const V8& a, const V8& b) { return { _mm512_add_pd(a.v, b.v) }; }
inline V8 sub(const V8& a, const V8& b) { return { _mm512_sub_pd(a.v, b.v) }; }
inline V8 mul(const V8& a, const V8& b) { return { _mm512_mul_pd(a.v, b.v) }; }
inline V8 div(const V8& a, const V8& b) { return { _mm512_div_pd(a.v, b.v) }; }
inline V8 neg(const V8& a) { return { _mm512_sub_pd(_mm512_setzero_pd(), a.v) }; }
inline V8 mad(const V8& a, const V8& b, const V8& c) { return { _mm512_fmadd_pd(a.v, b.v, c.v) }; }
inline V8 vsqrt(const V8& a) { return { _mm512_sqrt_pd(a.v) }; }
inline V8 vabs(const V8& a) { return { _mm512_abs_pd(a.v) }; }
inline V8::Mask lt(const V8& a, const V8& b) { return { _mm512_cmp_pd_mask(a.v, b.v, _CMP_LT_OQ) }; }
inline V8::Mask le(const V8& a, const V8& b) { return { _mm512_cmp_pd_mask(a.v, b.v, _CMP_LE_OQ) }; }
inline V8 select(const V8::Mask& m, const V8& a, const V8& b) { return { _mm512_mask_blend_pd(m.k, b.v, a.v) }; }
inline V8::Mask mand(const V8::Mask& a, const V8::Mask& b) { return { (__mmask8)(a.k & b.k) }; }
inline V8 clampNegative(const V8& a) { return { _mm512_mask_blend_pd(_mm512_cmp_pd_mask(a.v, _mm512_setzero_pd(), _CMP_LT_OQ), a.v, _mm512_setzero_pd()) }; }
#endif

// ---------------------------------------------------------------- two vectors side by side
template <class V> struct PairMask { typename V::Mask lo, hi; };
template <class V> struct Pair
{
    enum { W = 2 * V::W };
    V lo, hi;
    typedef PairMask<V> Mask;
    static Pair splat(double k) { return { V::splat(k), V::splat(k) }; }
    static Pair load(const double* p) { return { V::load(p), V::load(p + V::W) }; }
    void store(double* p) const { lo.store(p); hi.store(p + V::W); }
};
template <class V> inline Pair<V> add(const Pair<V>& a, const Pair<V>& b) { return { add(a.lo, b.lo), add(a.hi, b.hi) }; }
template <class V> inline Pair<V> sub(const Pair<V>& a, const Pair<V>& b) { return { sub(a.lo, b.lo), sub(a.hi, b.hi) }; }
template <class V> inline Pair<V> mul(const Pair<V>& a, const Pair<V>& b) { return { mul(a.lo, b.lo), mul(a.hi, b.hi) }; }
template <class V> inline Pair<V> div(const Pair<V>& a, const Pair<V>& b) { return { div(a.lo, b.lo), div(a.hi, b.hi) }; }
template <class V> inline Pair<V> neg(const Pair<V>& a) { return { neg(a.lo), neg(a.hi) }; }
template <class V> inline Pair<V> mad(const Pair<V>& a, const Pair<V>& b, const Pair<V>& c) { return { mad(a.lo, b.lo, c.lo), mad(a.hi, b.hi, c.hi) }; }
template <class V> inline Pair<V> vsqrt(const Pair<V>& a) { return { vsqrt(a.lo), vsqrt(a.hi) }; }
template <class V> inline Pair<V> clampNegative(const Pair<V>& a) { return { clampNegative(a.lo), clampNegative(a.hi) }; }
template <class V> inline Pair<V> vabs(const Pair<V>& a) { return { vabs(a.lo), vabs(a.hi) }; }
template <class V> inline PairMask<V> lt(const Pair<V>& a, const Pair<V>& b) { return { lt(a.lo, b.lo), lt(a.hi, b.hi) }; }
template <class V> inline PairMask<V> le(const Pair<V>& a, const Pair<V>& b) { return { le(a.lo, b.lo), le(a.hi, b.hi) }; }
template <class V> inline PairMask<V> mand(const PairMask<V>& a, const PairMask<V>& b) { return { mand(a.lo, b.lo), mand(a.hi, b.hi) }; }
template <class V> inline Pair<V> select(const PairMask<V>& m, const Pair<V>& a, const Pair<V>& b) { return { select(m.lo, a.lo, b.lo), select(m.hi, a.hi, b.hi) }; }

} // namespace simd
} // namespace lop4p

#endif // LOP4P_SIMD_H
