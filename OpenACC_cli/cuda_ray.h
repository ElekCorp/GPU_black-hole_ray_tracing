// The ray tracer: geodesic equation, integrator plumbing, camera, hit tests and the GPU kernel.
//
//   christoffel()      d(v)/d(lambda) of a light ray in the Kerr-Newman metric (generated code)
//   RK_*_integrator    one integrator step + step size control
//   initial_velocity() the ray through pixel (i, j) of the (zoomed) screen (camera precision FP_zoom)
//   equator_crossing() did the last step cross the disk plane, and where (refine_crossing())
//   trace_ray()        follows one ray until it hits something; returns a ray_result
//   ray_step_T()       the kernel: trace_ray() for every pixel, on the GPU
#ifndef CUDA_RAY_H
#define CUDA_RAY_H

#include <math.h>
#include <stdint.h>

#include "black_hole.h"
#include "rk_generated.h"

template <class FP>
inline FP pown(FP const x, int const n);
template <class FP>
inline bool fold_pole(FP* const __restrict__ x, FP* const __restrict__ v, FP* const __restrict__ k);

// ---------------------------------------------------------------------------------------------
// Geodesic equation
// ---------------------------------------------------------------------------------------------

// Generated: tools/gen_christoffel.py variant LSD_none_O3c5_a0 (chosen by tests/bench_christoffel.cpp;
// regenerate with  gen_christoffel.py && make bench_christoffel && gen_christoffel.py --install NAME).
template <class FP>
inline void christoffel(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ v, FP* const __restrict__ ch)
{
    if (hole.a == FP(0))
    {
        FP const Q = hole.Q;
        FP const rs = hole.rs;
        FP const sn = sin(x[2]);
        FP const cs = cos(x[2]);
        FP const Dl = x[1] * x[1] - rs * x[1] + Q * Q;
        FP const iDl = FP(1) / Dl;
        FP const isn = FP(1) / sn;
        FP const ir = FP(1) / x[1];
        FP w1, w2, w3, w4, w5, w6, w7, L0, L1, L2, L3, u1;
        w1 = v[1]*x[1];
        w2 = pown(sn,2);
        w3 = -w2*w1;
        w4 = pown(x[1],2);
        w5 = w4*sn*cs;
        w6 = -v[2]*w5;
        w3 = w3+w6;
        w3 = 2*v[3]*w3;
        w6 = pown(v[3],2);
        w5 = w6*w5;
        w1 = v[2]*w1;
        w1 = -2*w1+w5;
        w2 = w2*w6;
        w5 = pown(v[2],2);
        w2 = w2+w5;
        w2 = x[1]*w2;
        w5 = FP(1.0/2.0)*rs;
        w6 = ir*Dl;
        w7 = w5+w6;
        w7 = ir*w7;
        w7 = -1+w7;
        w7 = ir*w7*pown(v[0],2);
        w5 = -w5+x[1];
        w4 = iDl*w5*w4;
        w4 = -x[1]+w4;
        w4 = iDl*w4*pown(v[1],2);
        w2 = w7+w4+w2;
        w4 = -rs-2*w6;
        w4 = ir*w4;
        w4 = 2+w4;
        w4 = v[1]*v[0]*ir*w4;
        L0 = (w4);
        L1 = (w2);
        L2 = (w1);
        L3 = (w3);
        u1 = pown(ir, 2);
        ch[0] = -L0*iDl*pown(x[1], 2);
        ch[1] = Dl*L1*u1;
        ch[2] = L2*u1;
        ch[3] = L3*pown(isn, 2)*u1;
        return;
    }
    FP const a = hole.a;
    FP const Q = hole.Q;
    FP const rs = hole.rs;
    FP const sn = sin(x[2]);
    FP const cs = cos(x[2]);
    FP const Sg = x[1] * x[1] + a * a * cs * cs;
    FP const Dl = x[1] * x[1] - rs * x[1] + a * a + Q * Q;
    FP const iSg = FP(1) / Sg;
    FP const iDl = FP(1) / Dl;
    FP const isn = FP(1) / sn;
    FP w1, w2, w3, w4, w5, w6, w7, w8, w9, w10, w11, w12, w13, w14, w15, w16, w17, w18, w19, w20, w21, L0, L1, L2, L3, u1, u2, u3, u4, u5;
    w1 = pown(x[1],2);
    w2 = pown(iSg,2);
    w3 = w1*w2;
    w4 = w3-iSg;
    w5 = 2*x[1];
    w4 = w4*w5;
    w6 = pown(a,2);
    w7 = w6*w2;
    w8 = w7*x[1];
    w4 = w4+w8;
    w8 = w4*w6;
    w9 = -w3+2*iSg;
    w9 = w9*pown(x[1],3);
    w8 = -w9+w8;
    w10 = iSg*Dl;
    w11 = w10-1;
    w12 = x[1]*iSg;
    w13 = w11*w12;
    w14 = iSg*rs;
    w15 = w14+2*w13;
    w16 = pown(sn,2);
    w17 = -w15*w6*w16;
    w8 = 2*w8+w17;
    w17 = w16*v[1];
    w8 = w8*w17;
    w3 = w7+2*w3;
    w3 = w3*w6;
    w7 = pown(x[1],4);
    w18 = w7*w2;
    w3 = w3+w18-2*w10;
    w3 = w3*w6;
    w10 = w16*w2;
    w18 = w10*pown(a,4);
    w19 = w18*Dl;
    w3 = w3-w19;
    w3 = w3*w16;
    w1 = 2*w1;
    w1 = w1*iSg;
    w19 = w6*iSg;
    w1 = w1+w19;
    w1 = w1*w6;
    w7 = w7*iSg;
    w1 = w3+w1+w7;
    w3 = cs*sn;
    w7 = 2*v[2];
    w7 = w7*w3;
    w20 = -w1*w7;
    w8 = w8+w20;
    w8 = v[3]*w8;
    w12 = w12*rs;
    w20 = pown(Q,2);
    w21 = w20*iSg;
    w12 = w12-w21;
    w12 = w12*a;
    w21 = x[1]*rs;
    w20 = w20-w21;
    w2 = w2*w20;
    w20 = w16*w2*pown(a,3);
    w12 = w12-w20;
    w20 = w12*w7;
    w2 = w2*w5;
    w2 = w2+w14;
    w2 = w2*a;
    w17 = w17*w2;
    w17 = w20+w17;
    w20 = v[0]*w17;
    w8 = w20+w8;
    w12 = v[0]*w12;
    w1 = v[3]*w1;
    w1 = -2*w12+w1;
    w1 = v[3]*w1;
    w11 = w19*w11;
    w11 = w11-w18;
    w12 = pown(v[0],2);
    w18 = -w11*w12;
    w19 = pown(v[2],2);
    w20 = pown(v[1],2);
    w21 = -iDl*w20;
    w21 = w19+w21;
    w21 = w6*w21;
    w1 = w1+w18+w21;
    w1 = w3*w1;
    w3 = -v[1]*v[2]*w5;
    w1 = w3+w1;
    w3 = -FP(1.0/2.0)*rs+x[1];
    w3 = iDl*Sg*w3;
    w3 = -x[1]+w3;
    w3 = w3*w20;
    w18 = v[1]*w6*w7;
    w3 = w18+w3;
    w3 = iDl*w3;
    w13 = w13+FP(1.0/2.0)*w14;
    w10 = w10*w6;
    w14 = -x[1]*w10;
    w14 = w14+w13;
    w12 = w14*w12;
    w13 = w13*w16;
    w4 = w13-w4;
    w4 = w6*w4;
    w4 = w9+w4;
    w4 = v[3]*w4;
    w2 = -v[0]*w2;
    w2 = w2+w4;
    w2 = v[3]*w16*w2;
    w4 = x[1]*w19;
    w2 = w2+w12+w4+w3;
    w3 = w5*w10;
    w3 = w3-w15;
    w3 = v[1]*w3;
    w4 = w11*w7;
    w3 = w3+w4;
    w3 = v[0]*w3;
    w4 = v[3]*w17;
    w3 = w3+w4;
    L0 = (w3);
    L1 = (w2);
    L2 = (w1);
    L3 = (w8);
    u1 = L0*iDl;
    u2 = L3*iDl;
    u3 = a*rs*x[1];
    u4 = pown(Q, 2);
    u5 = pown(a, 2);
    ch[0] = iSg*(-2*L0*iDl*u5*pown(x[1], 2) + L0*pown(sn, 2)*u5 + L3*a*iDl*u4 - pown(a, 4)*u1 - u1*pown(x[1], 4) - u2*u3);
    ch[1] = Dl*L1*iSg;
    ch[2] = L2*iSg;
    ch[3] = iSg*(L3*pown(isn, 2) + a*u1*u4 - u1*u3 - u2*u5);
}

// The Hamiltonian form of the same geodesics: H = 1/2 g^ab p_a p_b with the covariant momentum p,
//   kx = dx/dlambda = g^-1 p,   kp = dp/dlambda = -1/2 (d g^-1 / dx) p p
// (kp[0] = kp[3] = 0: p_t and p_phi are conserved).  Used by the RK_X_adaptive_ham integrators.
// Generated: tools/gen_christoffel.py --hamiltonian variant H_SD_s2_O3x_a0 (chosen by
// bench_hamiltonian; see tools/gen_christoffel.py).
template <class FP>
inline void hamiltonian(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ p, FP* const __restrict__ kx, FP* const __restrict__ kp)
{
    if (hole.a == FP(0))
    {
        FP const Q = hole.Q;
        FP const rs = hole.rs;
        FP const sn = sin(x[2]);
        FP const cs = cos(x[2]);
        FP const Dl = x[1] * x[1] - rs * x[1] + Q * Q;
        FP const iDl = FP(1) / Dl;
        FP const isn = FP(1) / sn;
        FP const ir = FP(1) / x[1];
        FP w1, w2, w3, w4, w5, w6, w7;
        w1 = pown(p[3],2);
        w2 = pown(ir,2);
        w3 = -cs*w1*pown(isn,3)*w2;
        w4 = pown(isn,2);
        w1 = -w1*w4;
        w5 = pown(p[1],2);
        w6 = -Dl*w5;
        w7 = pown(p[2],2);
        w1 = -w7+w1+w6;
        w1 = ir*w1;
        w6 = FP(1.0/2.0)*rs;
        w7 = -w5*w6;
        w1 = w7+w1;
        w1 = ir*w1;
        w1 = w5+w1;
        w1 = ir*w1;
        w5 = iDl*pown(x[1],2);
        w6 = -w6+x[1];
        w6 = w6*w5;
        w6 = -x[1]+w6;
        w6 = iDl*w6*pown(p[0],2);
        w1 = w1+w6;
        w4 = -p[3]*w4*w2;
        w6 = -p[2]*w2;
        w2 = -Dl*p[1]*w2;
        w5 = p[0]*w5;
        kx[0] = (w5);
        kx[1] = (w2);
        kx[2] = (w6);
        kx[3] = (w4);
        kp[1] = (w1);
        kp[2] = (w3);
        kp[0] = FP(0);   // p_t and p_phi are conserved
        kp[3] = FP(0);
        return;
    }
    FP const a = hole.a;
    FP const Q = hole.Q;
    FP const rs = hole.rs;
    FP const sn = sin(x[2]);
    FP const cs = cos(x[2]);
    FP const Sg = x[1] * x[1] + a * a * cs * cs;
    FP const Dl = x[1] * x[1] - rs * x[1] + a * a + Q * Q;
    FP const iSg = FP(1) / Sg;
    FP const iDl = FP(1) / Dl;
    FP const isn = FP(1) / sn;
    FP w1, w2, w3, w4, w5, w6, w7, w8, w9, w10, w11, w12, w13, w14, w15, w16, w17, w18;
    w1 = pown(a,4);
    w2 = pown(p[0],2);
    w3 = w1*w2;
    w4 = a*p[0];
    w5 = pown(w4,2);
    w6 = pown(x[1],2);
    w7 = -w6*w5;
    w7 = -2*w3+w7;
    w7 = w7*w6;
    w8 = rs*x[1];
    w9 = pown(Q,2);
    w10 = -2*w8+2*w9;
    w11 = p[0]*p[3];
    w10 = pown(a,3)*w11*w10;
    w12 = pown(p[3],2);
    w13 = w5+w12;
    w14 = -w13*w1;
    w7 = w14+w7+w10;
    w7 = iDl*w7;
    w10 = pown(p[1],2);
    w14 = w10*Dl;
    w15 = pown(p[2],2);
    w14 = w15+w14+w5;
    w15 = pown(a,2);
    w16 = w15*w14;
    w17 = pown(cs,2);
    w3 = -w17*w3;
    w3 = w3+w7+w16;
    w3 = sn*w3;
    w7 = isn*w12*w15;
    w3 = w7+w3;
    w3 = iSg*cs*w3;
    w7 = -pown(isn,3)*w12;
    w16 = sn*w5;
    w7 = w7+w16;
    w7 = cs*w7;
    w3 = w3+w7;
    w3 = iSg*w3;
    w7 = w6*w2;
    w2 = -a*w2;
    w2 = 2*w11+w2;
    w2 = a*w2;
    w2 = w2-FP(1.0/2.0)*w7;
    w2 = w2*w6;
    w11 = w13*w15;
    w13 = w4*p[3];
    w16 = w13*w9;
    w13 = w13*rs;
    w18 = -x[1]*w13;
    w2 = w18+w16-FP(1.0/2.0)*w11+w2;
    w2 = rs*w2;
    w18 = w7+2*w5;
    w18 = w18*w6;
    w11 = w18+w11;
    w11 = w11*x[1];
    w18 = 2*x[1];
    w16 = w18*w16;
    w11 = w11-w16;
    w2 = w2+w11;
    w2 = iDl*w2;
    w7 = -w5-w7;
    w7 = w7*w18;
    w2 = w2+w7-w13;
    w2 = iDl*w2;
    w7 = pown(isn,2);
    w12 = -w7*w12;
    w5 = w17*w5;
    w5 = w5+w12-w14;
    w5 = x[1]*w5;
    w12 = w6*w13;
    w11 = 2*w12+w11;
    w11 = iDl*w11;
    w5 = w11+w5;
    w5 = iSg*w5;
    w11 = x[1]-FP(1.0/2.0)*rs;
    w10 = w10*w11;
    w2 = w5+w2+w10;
    w2 = iSg*w2;
    w5 = w8-w9;
    w4 = w4*w5;
    w8 = p[3]*w15;
    w4 = w8+w4;
    w4 = iDl*w4;
    w7 = -p[3]*w7;
    w4 = w7+w4;
    w4 = iSg*w4;
    w7 = -iSg*p[2];
    w8 = -iSg*p[1]*Dl;
    w5 = w5*a*p[3];
    w9 = 2*p[0];
    w9 = w15*w9;
    w10 = p[0]*w6;
    w9 = w9+w10;
    w6 = w9*w6;
    w1 = p[0]*w1;
    w1 = w1+w6+w5;
    w1 = iDl*w1;
    w5 = w17-1;
    w5 = w15*p[0]*w5;
    w1 = w1+w5;
    w1 = iSg*w1;
    kx[0] = (w1);
    kx[1] = (w8);
    kx[2] = (w7);
    kx[3] = (w4);
    kp[1] = (w2);
    kp[2] = (w3);
    kp[0] = FP(0);   // p_t and p_phi are conserved
    kp[3] = FP(0);
}

// p_a = g_ab v^b: the covariant momentum of the camera ray, for the Hamiltonian integrators.
// Kerr-Newman in Boyer-Lindquist coordinates, signature (+,-,-,-) as in tools/gen_christoffel.py.
template <class FP>
inline void lower_index(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ v, FP* const __restrict__ p)
{
    FP const r = x[1];
    FP const a = hole.a;
    FP const sn = sin(x[2]);
    FP const cs = cos(x[2]);
    FP const s2 = sn * sn;
    FP const Sg = r * r + a * a * cs * cs;
    FP const Dl = r * r - hole.rs * r + a * a + hole.Q * hole.Q;
    FP const M = hole.rs * r - hole.Q * hole.Q;
    FP const gtt = (Dl - a * a * s2) / Sg;
    FP const gtp = a * s2 * M / Sg;
    FP const gpp = -s2 * ((r * r + a * a) * (r * r + a * a) - Dl * a * a * s2) / Sg;
    p[0] = gtt * v[0] + gtp * v[3];
    p[1] = -Sg / Dl * v[1];
    p[2] = -Sg * v[2];
    p[3] = gtp * v[0] + gpp * v[3];
}

// x^n for a small integer n (christoffel() uses n = -2..4).
template <class FP>
inline FP pown(FP const x, int const n)
{
    switch (n)
    {
        case -2: return FP(1) / (x * x);
        case -1: return FP(1) / x;
        case 0: return FP(1);
        case 1: return x;
        case 2: return x * x;
        case 3: return x * x * x;
        case 4: { FP const x2 = x * x; return x2 * x2; }
        case 5: { FP const x2 = x * x; return x2 * x2 * x; }
        case 6: { FP const x3 = x * x * x; return x3 * x3; }
    }
    FP result = FP(1);   // any other n, by repeated squaring
    FP base = n < 0 ? FP(1) / x : x;
    for (unsigned long long e = n < 0 ? -(long long)n : n; e; e >>= 1)
    {
        if (e & 1) result *= base;
        base *= base;
    }
    return result;
}

// ---------------------------------------------------------------------------------------------
// Integrators
// ---------------------------------------------------------------------------------------------
//
// An integrator is a type, the template argument of trace_ray(), with
//   static void init(hole, x, v, k)          called once before the first step
//   static FP advance(hole, x, v, k, de)     one step: updates x and v, returns the step length
//                                            taken and sets de to the next step's proposal
//   static void fixed_step(hole, x, v, k, h) one step of exactly h, no step-size control; k must
//                                            hold what it held when x, v were reached (the disk
//                                            refinement redoes part of a step with it), and is
//                                            updated with the step
//   static void velocity(v, k, u)            u = dx/dlambda at the current state
//   static void fold(x, v, k)                fold_pole() for the integrator's state
//   static constexpr int K                   size of k
// k[K] is scratch the integrator keeps from one step to the next.  For the christoffel() form the
// state (x, v) is position and velocity, u = v and K = D (k = christoffel(x, v) for the
// error-controlled ones); for the Hamiltonian form (RK_X_adaptive_ham) v holds the covariant
// momentum p (init() lowers the camera velocity), k = (dx, dp) and K = 2D.
// A type rather than a function pointer, so the kernel calls everything by name and nvc++
// generates device code for it as usual.  Two kinds:
//
//  - RK_X_integrator (fixed weights, rk_generated.h's RK_GENERATED_METHODS): de comes from the
//    curvature heuristic step_size(); errormax is its accuracy knob.
//  - RK_X_adaptive_integrator (embedded pairs, RK_ADAPTIVE_METHODS): error-controlled steps.
//    Every attempt estimates its own local error from the difference of the pair's two
//    solutions; a step whose step_error() is > 1 is redone with a smaller de.  errormax is the
//    allowed local error per step, relative to 1 + |component|.

// Heuristic step size: de = min(de0, sqrt(errormax / sum|christoffel|)), so steps shrink where the
// geodesic bends.  The same rule for every fixed-weight integrator.
template <class FP>
inline void step_size(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ v, FP& de)
{
    FP ch[D];
    christoffel(hole, x, v, ch);

    FP sum = 0.0;
    for (int i = 0; i < D; ++i)
    {
        sum += fabs(ch[i]);
    }

    de = sqrt(hole.errormax / sum);
    if (de > hole.de0)
    {
        de = hole.de0;
    }
    else if (isnan(de))
    {
        de = hole.de0 / 10;
    }
}

#define RK_INTEGRATOR(f)                                                                              \
    struct f##_integrator                                                                             \
    {                                                                                                 \
        static constexpr int K = D;                                                                   \
        template <class FP>                                                                           \
        static inline void init(kerr_black_hole<FP> const&, FP const*, FP*, FP*) {}                   \
        template <class FP>                                                                           \
        static inline void velocity(FP const* v, FP const*, FP* u)                                    \
        {                                                                                             \
            for (int i = 0; i < D; ++i) u[i] = v[i];                                                  \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void fold(FP* x, FP* v, FP* k) { fold_pole(x, v, k); }                          \
        template <class FP>                                                                           \
        static inline void fixed_step(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,      \
                                      FP* const __restrict__ v, FP*, FP h)                            \
        {                                                                                             \
            f(hole, x, v, h);                                                                         \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline FP advance(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,           \
                                 FP* const __restrict__ v, FP*, FP& de)                               \
        {                                                                                             \
            FP const h = de;                                                                          \
            f(hole, x, v, de);                                                                        \
            step_size(hole, x, v, de);                                                                \
            return h;                                                                                 \
        }                                                                                             \
    };
#define X(f) RK_INTEGRATOR(f)
RK_GENERATED_METHODS(X)   // RK_BS3_integrator, RK_CK5_integrator, ...
#undef X

// Size of the error estimate of one adaptive step: the largest component of (ex, ev), the
// difference between the pair's two solutions, relative to 1 + |component| and to errormax.
// t (x[0]) is left out: nothing depends on it.  phi and phi' are weighted by sin(theta), so they
// count as distance along the circle of latitude: near a pole phi' ~ L / sin^2(theta) grows
// without bound while the ray itself is smooth there, and the raw phi error would make the
// controller crawl past the pole in millions of steps without making the ray any more accurate.  nan counts as accepted (fmax drops it), so a ray
// whose state breaks down ends at the nan test in trace_ray() instead of shrinking de forever.
template <class FP>
inline FP step_error(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ v, FP const* const __restrict__ xn, FP const* const __restrict__ vn, FP const* const __restrict__ ex, FP const* const __restrict__ ev)
{
    FP const sn = fmax(fabs(sin(x[2])), fabs(sin(xn[2])));
    FP e = 0;
    for (int i = 1; i < D; ++i)
    {
        FP const w = i == 3 ? sn : FP(1);
        e = fmax(e, w * fabs(ex[i]) / (1 + w * fmax(fabs(x[i]), fabs(xn[i]))));
    }
    for (int i = 0; i < D; ++i)
    {
        FP const w = i == 3 ? sn : FP(1);
        e = fmax(e, w * fabs(ev[i]) / (1 + w * fmax(fabs(v[i]), fabs(vn[i]))));
    }
    return e / hole.errormax;
}

// One accepted error-controlled step with the pair P (P::attempt is a generated RK_X_adaptive or
// RK_X_adaptive_ham).  k (P::K values) holds the derivative at (x, v) on entry and on exit.  Standard controller: the next de is
// 0.9 * err^(-1/(q+1)) times this one, at most 5x larger, at least 5x smaller, and at most de0.
template <class FP, class P>
inline FP adaptive_advance(kerr_black_hole<FP> const& hole, FP* const __restrict__ x, FP* const __restrict__ v, FP* const __restrict__ k, FP& de)
{
    FP xn[D];
    FP vn[D];
    FP kn[P::K];
    FP h = de;
    bool accepted = false;
    while (!accepted)   // ends: de -> 0 makes err -> 0
    {
        h = de;
        FP const err = P::attempt(hole, x, v, k, h, xn, vn, kn);
        FP const fac = FP(0.9) * pow(err, FP(-1) / FP(P::error_order + 1));   // err = 0: inf
        accepted = !(err > 1);
        if (accepted)
        {
            de = h * (fac < 5 ? fac : FP(5));
        }
        else
        {
            de = h * (fac > FP(0.2) ? fac : FP(0.2));
        }
    }
    for (int i = 0; i < D; ++i)
    {
        x[i] = xn[i];
        v[i] = vn[i];
    }
    for (int i = 0; i < P::K; ++i)
    {
        k[i] = kn[i];
    }
    if (de > hole.de0)
    {
        de = hole.de0;
    }
    return h;
}

#define RK_ADAPTIVE_INTEGRATOR(f, q)                                                                  \
    struct f##_integrator                                                                             \
    {                                                                                                 \
        static constexpr int error_order = q;                                                         \
        static constexpr int K = D;                                                                   \
        template <class FP>                                                                           \
        static inline FP attempt(kerr_black_hole<FP> const& hole, FP const* x, FP const* v,           \
                                 FP const* kv0, FP de, FP* xn, FP* vn, FP* kvn)                       \
        {                                                                                             \
            return f(hole, x, v, kv0, de, xn, vn, kvn);                                               \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void init(kerr_black_hole<FP> const& hole, FP const* x, FP* v, FP* k)           \
        {                                                                                             \
            christoffel(hole, x, v, k);                                                               \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void velocity(FP const* v, FP const*, FP* u)                                    \
        {                                                                                             \
            for (int i = 0; i < D; ++i) u[i] = v[i];                                                  \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void fold(FP* x, FP* v, FP* k) { fold_pole(x, v, k); }                          \
        template <class FP>                                                                           \
        static inline void fixed_step(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,      \
                                      FP* const __restrict__ v, FP* const __restrict__ k, FP h)       \
        {                                                                                             \
            FP xn[D], vn[D], kn[K];                                                                   \
            f(hole, x, v, k, h, xn, vn, kn);                                                          \
            for (int i = 0; i < D; ++i)                                                               \
            {                                                                                         \
                x[i] = xn[i];                                                                         \
                v[i] = vn[i];                                                                         \
            }                                                                                         \
            for (int i = 0; i < K; ++i) k[i] = kn[i];                                                 \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline FP advance(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,           \
                                 FP* const __restrict__ v, FP* const __restrict__ k, FP& de)          \
        {                                                                                             \
            return adaptive_advance<FP, f##_integrator>(hole, x, v, k, de);                           \
        }                                                                                             \
    };
#define X(f, q) RK_ADAPTIVE_INTEGRATOR(f, q)
RK_ADAPTIVE_METHODS(X)   // RK_BS3_adaptive_integrator, RK_CK5_adaptive_integrator, ...
#undef X

// The same pairs on the Hamiltonian form: v holds p, k = (dx/dlambda, dp/dlambda) from hamiltonian().
#define RK_HAMILTONIAN_INTEGRATOR(f, q)                                                               \
    struct f##_integrator                                                                             \
    {                                                                                                 \
        static constexpr int error_order = q;                                                         \
        static constexpr int K = 2 * D;                                                               \
        template <class FP>                                                                           \
        static inline FP attempt(kerr_black_hole<FP> const& hole, FP const* x, FP const* p,           \
                                 FP const* k0, FP de, FP* xn, FP* pn, FP* kn)                         \
        {                                                                                             \
            return f(hole, x, p, k0, de, xn, pn, kn);                                                 \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void init(kerr_black_hole<FP> const& hole, FP const* x, FP* v, FP* k)           \
        {                                                                                             \
            FP p[D];                                                                                  \
            lower_index(hole, x, v, p);                                                               \
            for (int i = 0; i < D; ++i) v[i] = p[i];                                                  \
            hamiltonian(hole, x, v, k, k + D);                                                        \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void velocity(FP const*, FP const* k, FP* u)                                    \
        {                                                                                             \
            for (int i = 0; i < D; ++i) u[i] = k[i];                                                  \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void fold(FP* x, FP* p, FP* k)                                                  \
        {                                                                                             \
            if (fold_pole(x, p, k)) k[D + 2] = -k[D + 2];   /* dp_theta/dlambda is odd in theta too */ \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void fixed_step(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,      \
                                      FP* const __restrict__ p, FP* const __restrict__ k, FP h)       \
        {                                                                                             \
            FP xn[D], pn[D], kn[K];                                                                   \
            f(hole, x, p, k, h, xn, pn, kn);                                                          \
            for (int i = 0; i < D; ++i)                                                               \
            {                                                                                         \
                x[i] = xn[i];                                                                         \
                p[i] = pn[i];                                                                         \
            }                                                                                         \
            for (int i = 0; i < K; ++i) k[i] = kn[i];                                                 \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline FP advance(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,           \
                                 FP* const __restrict__ p, FP* const __restrict__ k, FP& de)          \
        {                                                                                             \
            return adaptive_advance<FP, f##_integrator>(hole, x, p, k, de);                           \
        }                                                                                             \
    };
#define X(f, q) RK_HAMILTONIAN_INTEGRATOR(f, q)
RK_HAMILTONIAN_METHODS(X)   // RK_BS5_adaptive_ham_integrator, RK_CK5_adaptive_ham_integrator, ...
#undef X

// The integrator each precision uses unless a caller names one: error-controlled, so errormax is
// a bound on every step's local error rather than a knob of the step_size() heuristic.  Chosen
// 2026-12-06 with tests/bench_zoom.cpp (the fp64_showdown zoom, 1x..1e6x onto the shadow edge,
// against fp64 RK_Tsit5_adaptive at errormax 1e-11; all error-controlled methods converge to the
// same image there) and main's default frame, together with the errormax defaults in cli_parser.h:
//  - float:  RK_CK5_adaptive at errormax 3e-5.  Float is only usable to ~1e3x zoom whatever the
//            method; up to there it matches or beats the old RK_BS3 heuristic (3e-4) at every zoom
//            (1e3x: 96% vs 91% of pixels right) for +5% time on the default frame.
//  - double: RK_BS5_adaptive at errormax 3e-9.  More accurate than the old RK_CK5 heuristic (1e-5)
//            from 10x zoom on, and 6x faster on the default frame, 4x on the zoom.
template <class FP> struct default_integrator;
template <> struct default_integrator<float> { using type = RK_CK5_adaptive_integrator; };
template <> struct default_integrator<double> { using type = RK_BS5_adaptive_integrator; };
template <class FP>
using default_integrator_t = typename default_integrator<FP>::type;

// The same pairs on the Hamiltonian form (main --hamiltonian; errormax defaults in cli_parser.h:
// 3e-6 float, 1e-11 double).  Measured 2026-12-06 against the christoffel() defaults: main at
// 2560x1280, double, 7-10% faster with 2-100x smaller worst disk error (a = 0 and 0.024); float the
// same time with ~7x smaller p99.9 disk error.  The zoom benchmark at a = 0: up to 1e3x equal
// accuracy in 33% less time; at 1e6x worst agreement 0.9957 vs 0.9971 (3e-12 matches it, -25% time).
template <class FP> struct default_hamiltonian_integrator;
template <> struct default_hamiltonian_integrator<float> { using type = RK_CK5_adaptive_ham_integrator; };
template <> struct default_hamiltonian_integrator<double> { using type = RK_BS5_adaptive_ham_integrator; };
template <class FP>
using default_hamiltonian_integrator_t = typename default_hamiltonian_integrator<FP>::type;

// Most integration steps a ray may take before it is given up as an error pixel.
//
// A ray of affine length L needs about  integral max(1/de0, sqrt(sum|ch| / errormax)) dlambda
// <= L/de0 + C/sqrt(errormax)  steps (see step_size).  Measured on 2026-12-05 with
// tests/bench_zoom.cpp --max-steps (zoom 1x..1e6x onto the shadow edge, a = 0 and a = 0.024
// near-extremal, de0 = 0.01 and 1e-4, errormax 3e-3..1e-6, fp32 and fp64), the longest ray needed
// at most 3.3*sugar_ki/de0 + 57/sqrt(errormax) steps; this allows 4x that.  (The old limit,
// 1/errormax, cut real rays off at large errormax and was ~100x too generous at small ones.)
// The error-controlled integrators need fewer: on 2026-12-06 their longest rays (errormax 1e-3..
// 1e-10, same zoom) stayed under 0.4x that bound, so the same budget serves both kinds.
template <class FP>
inline int64_t step_budget(FP const errormax, FP const de0, FP const sugar_ki)
{
    double const n = 4.0 * (3.3 * double(sugar_ki) / double(de0) + 57.0 / sqrt(double(errormax)));
    return n < 1e12 ? int64_t(n) : int64_t(1e12);   // also catches errormax or de0 <= 0 (inf / nan)
}

// ---------------------------------------------------------------------------------------------
// Camera
// ---------------------------------------------------------------------------------------------

// The initial 4-velocity of the ray through pixel (i, j), in two steps:
//   screen_direction()  pixel -> unit direction in the camera's local flat frame (metric-independent)
//   camera_tetrad()     local direction -> coordinate 4-velocity (the only metric-specific part)
// Both run in FP_zoom (zoom_precision_t<FP> unless given).  At zoom Z, neighbouring pixels differ
// by ~1/Z of the frame, and the virtual screen is Z frames wide: the pixel position must resolve
// that, so the camera arithmetic is done wider than FP and only the result is rounded to FP.
//
// Zoom: the full image is a virtual screen of SZELESregi x MAGASregi pixels; the rendered
// SZELES x MAGAS frame shows its columns ikezd..iveg (and the rows from jkezd down, in the same
// aspect ratio).  Without zoom SZELESregi = iveg = SZELES and ikezd = jkezd = 0.

// The precision of the camera arithmetic: the wider of FP and double (float -> double, double ->
// double, long double -> long double).  Specialize it for another choice, e.g. a double-double
// type for zooms beyond what double resolves (~1e12x).  It needs +-*/, sqrt, sin, cos and
// conversion from FP and from int64_t.
template <class FP>
struct zoom_precision { using type = decltype(FP() + double()); };
template <class FP>
using zoom_precision_t = typename zoom_precision<FP>::type;

// Unit direction n (x, y, z) of pixel (i, j) in the camera frame: the screen at distance
// kepernyo_tav, height kepernyo_high, rotated by the axis-angle vector Omega.  The offset from the
// screen centre is taken in integers first, so it is exact whatever the zoom.
template <class FP_zoom, class FP>
inline void screen_direction(uint64_t const i, uint64_t const j, kerr_black_hole<FP> const& hole, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, FP_zoom* const n)
{
    FP_zoom const px = FP_zoom(iveg - ikezd) / FP_zoom(int64_t(hole.SZELES));   // virtual pixels per frame pixel
    // twice the offset of the frame's corner from the screen centre, in virtual pixels
    FP_zoom const i0 = FP_zoom(int64_t(2 * ikezd) - int64_t(SZELESregi));
    FP_zoom const j0 = FP_zoom(int64_t(MAGASregi) - int64_t(2 * jkezd));
    FP_zoom const scale = FP_zoom(hole.kepernyo_high) / FP_zoom(int64_t(MAGASregi));   // screen units per virtual pixel
    FP_zoom const xs = FP_zoom(hole.kepernyo_tav);
    FP_zoom const ys = scale * (j0 / 2 - FP_zoom(int64_t(j)) * px);
    FP_zoom const zs = scale * (i0 / 2 + FP_zoom(int64_t(i)) * px);
    FP_zoom const norm = sqrt(xs * xs + ys * ys + zs * zs);
    FP_zoom const d[3] = {xs / norm, ys / norm, zs / norm};

    // Rodrigues' formula R = cos(phi) I + sin(phi) [u]x + (1 - cos(phi)) u u^T, phi = |Omega|,
    // u = Omega / |Omega|
    FP_zoom const O[3] = {FP_zoom(hole.Omega_1), FP_zoom(hole.Omega_2), FP_zoom(hole.Omega_3)};
    FP_zoom const phi = sqrt(O[0] * O[0] + O[1] * O[1] + O[2] * O[2]);
    FP_zoom const u[3] = {phi == 0 ? FP_zoom(1) : O[0] / phi, phi == 0 ? FP_zoom(0) : O[1] / phi, phi == 0 ? FP_zoom(0) : O[2] / phi};
    FP_zoom const c = cos(phi);
    FP_zoom const s = sin(phi);
    FP_zoom const C = 1 - c;
    n[0] = (c + u[0] * u[0] * C) * d[0] + (u[0] * u[1] * C - u[2] * s) * d[1] + (u[0] * u[2] * C + u[1] * s) * d[2];
    n[1] = (u[0] * u[1] * C + u[2] * s) * d[0] + (c + u[1] * u[1] * C) * d[1] + (u[1] * u[2] * C - u[0] * s) * d[2];
    n[2] = (u[0] * u[2] * C - u[1] * s) * d[0] + (u[1] * u[2] * C + u[0] * s) * d[1] + (c + u[2] * u[2] * C) * d[2];
}

// The coordinate 4-velocity v of a photon that the camera, at (r_0, theta_0), sees arrive from
// the local direction n (x, y, z = the r, theta, phi axes of its orthonormal frame).  The frame is
// the Kerr-Newman Carter tetrad; orthonormal, so v (= e_t + n^a e_a) is null:
//   e_t = ((r^2+a^2) d_t + a d_phi) / (rho sqrt(Delta))     e_r = sqrt(Delta)/rho d_r
//   e_phi = (a sin^2(theta) d_t + d_phi) / (rho sin(theta))  e_theta = d_theta / rho
// For another metric, replace this with that metric's tetrad at the camera.
template <class FP_zoom, class FP>
inline void camera_tetrad(kerr_black_hole<FP> const& hole, FP_zoom const* const n, FP_zoom* const v)
{
    FP_zoom const r = FP_zoom(hole.r_0);
    FP_zoom const theta = FP_zoom(hole.theta_0);
    FP_zoom const a = FP_zoom(hole.a);
    FP_zoom const rs = FP_zoom(hole.rs);
    FP_zoom const Q = FP_zoom(hole.Q);
    FP_zoom const sn = sin(theta);
    FP_zoom const cs = cos(theta);
    FP_zoom const sqrt_delta = sqrt(r * r - rs * r + a * a + Q * Q);
    FP_zoom const rho = sqrt(r * r + a * a * cs * cs);

    v[0] = ((r * r + a * a) / sqrt_delta + n[2] * a * sn) / rho;
    v[1] = n[0] * sqrt_delta / rho;
    v[2] = n[1] / rho;
    v[3] = (a / sqrt_delta + n[2] / sn) / rho;
}

template <class FP, class FP_zoom = zoom_precision_t<FP>>
inline void initial_velocity(uint64_t const i, uint64_t const j, kerr_black_hole<FP> const& hole, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, FP* const v)
{
    FP_zoom n[3];
    FP_zoom vz[D];
    screen_direction(i, j, hole, SZELESregi, MAGASregi, ikezd, jkezd, iveg, n);
    camera_tetrad(hole, n, vz);
    for (int k = 0; k < D; ++k)
    {
        v[k] = FP(vz[k]);
    }
}

// ---------------------------------------------------------------------------------------------
// Hit tests
// ---------------------------------------------------------------------------------------------

// Did the last step cross the equatorial plane theta = pi/2 (the disk's plane), and where?
// (x0,v0) is the state at the start of the step, (x1,v1) at its end, h the step length taken
// (v = dx/dlambda).  Along the step every coordinate is approximated by the cubic Hermite
// polynomial through x0, x1 with slopes h*v0, h*v1.  The crossing theta(s) = pi/2, s in [0,1], is
// found with a bracketed Newton iteration; r_hit gets the interpolated r there.
// Returns 0: no crossing, 1: crossed from theta<pi/2 to theta>pi/2, 2: from theta>pi/2 to theta<pi/2.
// The interpolation is only as good as the step is short; refine_crossing() improves on it.
template <class FP>
inline int equator_crossing(FP const* const __restrict__ x0, FP const* const __restrict__ v0, FP const* const __restrict__ x1, FP const* const __restrict__ v1, FP const h, FP& s_hit, FP& r_hit)
{
    FP const fel_pi = FP(1.5707963267948966192313216916398);
    FP const f0 = x0[2] - fel_pi;
    FP const f1 = x1[2] - fel_pi;

    int oldal;
    if (f0 < 0 && f1 > 0)
    {
        oldal = 1;
    }
    else if (f0 > 0 && f1 < 0)
    {
        oldal = 2;
    }
    else
    {
        return 0;
    }

    FP const m0 = h * v0[2];
    FP const m1 = h * v1[2];

    FP s = f0 / (f0 - f1);   // first guess: linear interpolation
    FP lo = 0, hi = 1;       // the root is in [lo, hi]; f(lo) has the sign of f0
    for (int it = 0; it < 6; ++it)
    {
        FP const s2 = s * s;
        FP const s3 = s2 * s;
        FP const f = (2 * s3 - 3 * s2 + 1) * f0 + (s3 - 2 * s2 + s) * m0 + (3 * s2 - 2 * s3) * f1 + (s3 - s2) * m1;
        FP const df = (6 * s2 - 6 * s) * (f0 - f1) + (3 * s2 - 4 * s + 1) * m0 + (3 * s2 - 2 * s) * m1;

        if (f == 0)
        {
            break;
        }
        if ((f < 0) == (f0 < 0))
        {
            lo = s;
        }
        else
        {
            hi = s;
        }

        FP s_uj = s - f / df;
        if (!(s_uj > lo && s_uj < hi))   // Newton would leave the bracket (or df = 0 / nan): bisect
        {
            s_uj = (lo + hi) / 2;
        }
        s = s_uj;
    }

    FP const s2 = s * s;
    FP const s3 = s2 * s;
    r_hit = (2 * s3 - 3 * s2 + 1) * x0[1] + (s3 - 2 * s2 + s) * (h * v0[1]) + (3 * s2 - 2 * s3) * x1[1] + (s3 - s2) * (h * v1[1]);
    s_hit = s;
    return oldal;
}

// r where the ray crosses theta = pi/2, to the integrator's accuracy: one integrator step of
// length h_cross (= s_hit * h from equator_crossing()) from the state (x0, v0, k0) at the start of
// the crossing step, then one Newton step on theta along the velocity there.  Falls back to the
// interpolated r_interp if that correction is not small (grazing ray, theta' ~ 0) or not finite.
template <class FP, class RK>
inline FP refine_crossing(kerr_black_hole<FP> const& hole, FP const* const x0, FP const* const v0, FP const* const k0, FP const h_cross, FP const h, FP const r_interp)
{
    FP const fel_pi = FP(1.5707963267948966192313216916398);
    FP x[D] = {x0[0], x0[1], x0[2], x0[3]};
    FP v[D] = {v0[0], v0[1], v0[2], v0[3]};
    FP k[RK::K];
    for (int i = 0; i < RK::K; ++i) k[i] = k0[i];
    RK::fixed_step(hole, x, v, k, h_cross);
    FP u[D];
    RK::velocity(v, k, u);
    FP const dl = (fel_pi - x[2]) / u[2];   // affine length still to go to theta = pi/2
    FP const r = x[1] + u[1] * dl;
    return (fabs(dl) < FP(0.1) * fabs(h) && isfinite(r)) ? r : r_interp;
}

// A ray that passes over a pole leaves theta in [0, pi] (theta goes through 0 or pi).  That is the
// same point as (-theta, phi + pi) (or (2pi - theta, phi + pi)), with theta' reversed; the
// geodesic equation is unchanged by this map, with theta'' odd and the other accelerations even
// in it, so k's theta component flips too.  Folding the state back keeps theta = pi/2 the only
// disk crossing equator_crossing() has to look for: without it a ray past the pole crosses the
// disk at theta = -pi/2 or 3pi/2 unseen, and whether it gets past the pole or turns before it
// depends on where the steps land.
template <class FP>
inline bool fold_pole(FP* const __restrict__ x, FP* const __restrict__ v, FP* const __restrict__ k)
{
    FP const pi = FP(3.1415926535897932384626433832795);
    if (x[2] < 0 || x[2] > pi)
    {
        x[2] = x[2] < 0 ? -x[2] : 2 * pi - x[2];
        x[3] += pi;
        v[2] = -v[2];
        k[2] = -k[2];
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------------------------
// Tracing
// ---------------------------------------------------------------------------------------------

enum ray_outcome
{
    RAY_CAPTURED = 0,    // fell into the hole
    RAY_ESCAPED = 1,     // left the sugar_ki sphere
    RAY_DISK_A = 2,      // hit the disk, crossing theta = pi/2 upwards   (equator_crossing() == 1)
    RAY_DISK_B = 3,      // hit the disk, crossing theta = pi/2 downwards (equator_crossing() == 2)
    RAY_NONFINITE = -1,  // the state became nan / inf
    RAY_TIMEOUT = -2     // ran out of steps (step_budget)
};

template <class FP>
struct ray_result
{
    int outcome;     // ray_outcome
    FP a, b;         // disk: r and phi of the hit; escaped: theta and phi where it left; else 0
    int64_t steps;   // integration steps taken
};

// Follows the ray through pixel (i, j) until it hits the disk, falls in, escapes, breaks down
// (nan / inf) or uses up max_steps.  The tests run in that order after every step, so a step that
// both crosses the disk and ends inside the hole counts as a disk hit.
template <class FP, class RK>
inline ray_result<FP> trace_ray(kerr_black_hole<FP> const& hole, uint64_t const i, uint64_t const j, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, int64_t const max_steps)
{
    FP x[D] = {hole.t_0, hole.r_0, hole.theta_0, hole.phi_0};
    FP v[D];
    initial_velocity(i, j, hole, SZELESregi, MAGASregi, ikezd, jkezd, iveg, v);
    FP de = hole.de0;
    FP k[RK::K] = {};   // integrator scratch, see "Integrators"
    RK::init(hole, x, v, k);

    ray_result<FP> res = {RAY_TIMEOUT, 0, 0, 0};
    while (res.steps < max_steps)
    {
        FP const x_le[D] = {x[0], x[1], x[2], x[3]};   // state before the step, for the disk test
        FP const v_le[D] = {v[0], v[1], v[2], v[3]};
        FP k_le[RK::K];
        for (int i = 0; i < RK::K; ++i) k_le[i] = k[i];
        FP u_le[D];
        RK::velocity(v_le, k_le, u_le);
        FP const de_le = RK::advance(hole, x, v, k, de);
        ++res.steps;

        FP u[D];   // dx/dlambda at both ends of the step
        RK::velocity(v, k, u);
        FP s_hit, r_hit;
        int const oldal = equator_crossing(x_le, u_le, x, u, de_le, s_hit, r_hit);
        if (oldal != 0)
        {
            r_hit = refine_crossing<FP, RK>(hole, x_le, v_le, k_le, s_hit * de_le, de_le, r_hit);
        }
        if (oldal != 0 && r_hit > hole.sugar_kicsi && r_hit < hole.sugar_nagy)
        {
            res.outcome = RAY_DISK_A + oldal - 1;
            res.a = r_hit;
            res.b = x[3];
            return res;
        }
        RK::fold(x, v, k);
        if (x[1] < hole.sugar_be)
        {
            res.outcome = RAY_CAPTURED;
            return res;
        }
        if (x[1] > hole.sugar_ki)
        {
            res.outcome = RAY_ESCAPED;
            res.a = x[2];
            res.b = x[3];
            return res;
        }
        if (!(isfinite(x[0]) && isfinite(x[1]) && isfinite(x[2]) && isfinite(x[3])))
        {
            res.outcome = RAY_NONFINITE;
            return res;
        }
    }
    return res;   // RAY_TIMEOUT
}

// Pixel-to-thread mapping.  nvc++ gives consecutive iterations of the kernel loop to consecutive
// threads of a warp.  A warp runs until its slowest ray is done, so it should trace rays that need
// similar numbers of steps: neighbouring ones.  Each warp therefore traces a TILE_W x TILE_H
// block of pixels rather than 32 pixels of one row.  Near the shadow edge, where step counts vary
// most, a row of 32 often crosses the edge while a compact block less often does: on the zoom
// benchmark (tests/bench_zoom.cpp, 1x to 1e6x onto the shadow edge, RTX 4070 SUPER) 4x8 tiles
// were 1.20x faster in fp32 and 1.11x in fp64 than rows (8x4: 1.16x / 1.10x), 1.03-1.07x on an
// unzoomed frame, with identical images.
constexpr uint64_t TILE_W = 4;
constexpr uint64_t TILE_H = 8;

// Number of loop iterations covering a SZELES x MAGAS frame with tw x th tiles (the frame rounded
// up to whole tiles; tile_pixel() returns false for the padding).
inline uint64_t tile_count(uint64_t const SZELES, uint64_t const MAGAS, uint64_t const tw, uint64_t const th)
{
    return ((SZELES + tw - 1) / tw) * ((MAGAS + th - 1) / th) * tw * th;
}

// Pixel (i, j) of loop iteration k: tiles row by row, pixels inside a tile row by row.
inline bool tile_pixel(uint64_t const k, uint64_t const SZELES, uint64_t const MAGAS, uint64_t const tw, uint64_t const th, uint64_t& i, uint64_t& j)
{
    uint64_t const lane = k % (tw * th);
    uint64_t const tile = k / (tw * th);
    uint64_t const tx = (SZELES + tw - 1) / tw;
    i = (tile % tx) * tw + lane % tw;
    j = (tile / tx) * th + lane / tw;
    return i < SZELES && j < MAGAS;
}

// The kernel: one ray per pixel.  szin[i * MAGAS + j] (column-major) gets the disk radius at the
// hit for disk pixels, 0 for rays that fall in or escape, and -1 for nan / inf / out of steps.
// Zoom arguments: see initial_velocity().
template <class FP, class RK = default_integrator_t<FP>>
inline void ray_step_T(FP* const szin, uint64_t const SZELES, uint64_t const MAGAS, FP const* const xd, FP const* const Omega, FP const a, FP const Q, FP const rs, FP const errormax, FP const de0, FP const kepernyo_high, FP const kepernyo_tav, FP const sugar_ki, FP const gyuru_sugar_kicsi, FP const gyuru_sugar_nagy, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg)
{
    kerr_black_hole<FP> const hole(SZELES, MAGAS, xd, Omega, a, Q, rs, errormax, de0, kepernyo_high, kepernyo_tav, sugar_ki, gyuru_sugar_kicsi, gyuru_sugar_nagy);
    int64_t const max_steps = step_budget(errormax, de0, sugar_ki);
    uint64_t const n = tile_count(SZELES, MAGAS, TILE_W, TILE_H);

#pragma acc parallel loop copyout(szin[0:SZELES*MAGAS])
    for (uint64_t k = 0; k < n; k++)
    {
        uint64_t i, j;
        if (!tile_pixel(k, SZELES, MAGAS, TILE_W, TILE_H, i, j))
        {
            continue;
        }
        ray_result<FP> const r = trace_ray<FP, RK>(hole, i, j, SZELESregi, MAGASregi, ikezd, jkezd, iveg, max_steps);
        FP value = 0;   // captured / escaped
        if (r.outcome == RAY_DISK_A || r.outcome == RAY_DISK_B)
        {
            value = r.a;
        }
        else if (r.outcome < 0)
        {
            value = -1;
        }
        szin[i * MAGAS + j] = value;
    }
}

#endif // CUDA_RAY_H
