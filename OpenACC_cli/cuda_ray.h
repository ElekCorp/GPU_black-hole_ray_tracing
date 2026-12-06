// The ray tracer: geodesic equation, integrator plumbing, camera, hit tests and the GPU kernel.
//
//   christoffel()      d(v)/d(lambda) of a light ray in the Kerr-Newman metric (generated code)
//   RK_*_integrator    one integrator step + step size control
//   initial_velocity() the ray through pixel (i, j) of the (zoomed) screen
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

// ---------------------------------------------------------------------------------------------
// Geodesic equation
// ---------------------------------------------------------------------------------------------

template <class FP>
inline void christoffel(kerr_black_hole<FP> const& hole, FP const* const __restrict__ x, FP const* const __restrict__ v, FP* const __restrict__ ch)
{
    FP a = hole.a;
    FP Q = hole.Q;
    FP rs = hole.rs;

    FP x0 = pown(x[1], 3);
    FP x1 = rs*x0;
    FP x2 = pown(Q, 2);
    FP x3 = pown(x[1], 2);
    FP x4 = x2*x3;
    FP x5 = pown(a, 2);
    FP x6 = cos(x[2]);
    FP x7 = pown(x6, 2);
    FP x8 = x5*x7;
    FP x9 = rs*x[1];
    FP x10 = -x1 + x2*x8 + x4 - x8*x9;
    FP x11 = x2 - x9;
    FP x12 = sin(x[2]);
    FP x13 = pown(x12, 2);
    FP x14 = x13*x5;
    FP x15 = x3 + x8;
    FP x16 = x14 + x15;
    FP x17 = x11*x16;
    FP x18 = x10*x17;
    FP x19 = x14 - x2 - x5 + x8 + x9;
    FP x20 = -x19;
    FP x21 = pown(x[1], 6);
    FP x22 = pown(a, 4);
    FP x23 = x22*x3;
    FP x24 = pown(x[1], 4);
    FP x25 = 2*x5;
    FP x26 = pown(a, 6);
    FP x27 = x14*x24;
    FP x28 = x13*x23;
    FP x29 = x1*x14;
    FP x30 = cos(4*x[2]);
    FP x31 = (1.0/8.0)*x30;
    FP x32 = 1.0/8.0 - x31;
    FP x33 = x22*x32;
    FP x34 = x14*x4;
    FP x35 = x2*x22;
    FP x36 = x21 - x23*x32 + 2*x23*x7 + x23 + x24*x25 + x24*x8 - x26*x32 + x26*x7 - x27 - x28 + x29 - x32*x35 + x33*x9 - x34;
    FP x37 = a*v[0];
    FP x38 = x14*x9;
    FP x39 = -x14*x3 + x24;
    FP x40 = x22 + x25*x3;
    FP x41 = -x13*x2*x5 - x13*x22 + x38 + x39 + x40;
    FP x42 = 2*x13*x22;
    FP x43 = 2*x3;
    FP x44 = x14*x41 + x15*(-2*x14*x2 - x14*x43 + x24 + 2*x38 + x40 - x42);
    FP x45 = -x11*x16;
    FP x46 = x12*x6;
    FP x47 = 2*v[2];
    FP x48 = 2*x[1];
    FP x49 = rs*x15;
    FP x50 = x11*x48 + x49;
    FP x51 = x10*x14;
    FP x52 = x50*x51;
    FP x53 = x15*x48;
    FP x54 = -x14;
    FP x55 = x11 + x3 + x5;
    FP x56 = x48*(x54 + x55) + x49 - x53;
    FP x57 = x14*x49 - x41*x48 + x53*(x25 + x43 + x54);
    FP x58 = v[3]*x13;
    FP x59 = pown(x15, 2);
    FP x60 = pown(x[1], 5);
    FP x61 = x22*x9;
    FP x62 = x24*x5;
    FP x63 = pown(x12, 4);
    FP x64 = 2*x13;
    FP x65 = 1/(x59*(-rs*x60 - x1*x25 + x2*x24 + x21 + x23*x63 + 3*x23 + x25*x4 + x26*x63 - x26*x64 + x26 - 2*x27 - 4*x28 + 2*x29 - 2*x34 + x35*x63 - x35*x64 + x35 + x42*x9 - x61*x63 - x61 + 3*x62));
    FP x66 = pown(x55, 2);
    FP x67 = pown(v[1], 2);
    FP x68 = 2*x[2];
    FP x69 = x5*sin(x68);
    FP x70 = v[2]*x55;
    FP x71 = x59*x70;
    FP x72 = pown(v[0], 2);
    FP x73 = pown(v[3], 2);
    FP x74 = 1/(pown(x15, 3)*x55);
    FP x75 = cos(x68);
    FP x76 = x5*x75;
    FP x77 = rs*x26;
    FP x78 = x35*x[1];
    FP x79 = (1.0/2.0)*rs;
    FP x80 = rs*x23;
    FP x81 = x0*x2*x25;
    FP x82 = x30 + 1;
    FP x83 = x10 + x22*x7 + x3*x5 + x3*x8 - x33 + x39;
ch[0] = x65*(a*x46*x47*(-v[3]*(x10*x44 + x36*x45) - x37*(x18 + x20*x36)) + v[1]*(-a*x58*(x10*x57 + x36*x50) + v[0]*(x36*x56 + x52)));
ch[1] = x74*(-x37*x50*x58*x66 + (1.0/2.0)*x59*x67*(x15*(-rs + 2*x[1]) - x48*x55) + (1.0/2.0)*x66*(x13*x57*x73 + x56*x72) + x71*(v[1]*x69 + x70*x[1]));
ch[2] = x74*(x46*x55*(2*v[3]*x17*x37 + x19*x5*x72 + x44*x73) - 1.0/8.0*x67*x69*pown(x43 + x5 + x76, 2) + x71*(-v[1]*x48 + (1.0/2.0)*v[2]*x69));
ch[3] = x65*(v[1]*x12*(v[3]*(x52 - x57*x83) + x37*(-rs*x21 + 2*x2*x60 + x23*x75*x79 - x24*x76*x79 + (1.0/16.0)*x30*x77 + (1.0/4.0)*x30*x78 - x31*x80 - x62*x79 + (15.0/32.0)*x75*x77 + x75*x78 + x75*x81 + (1.0/8.0)*x77*x82 + (1.0/32.0)*x77*cos(6*x[2]) + (3.0/16.0)*x77 + (3.0/4.0)*x78 + (1.0/4.0)*x80*x82 + (1.0/8.0)*x80 + x81)) + x47*x6*(-v[3]*(x14*x18 + x44*x83) + x37*(x20*x51 + x45*x83)))/x12;

}

// x^n for a small integer n (christoffel() uses n = 2..6).
template <class FP>
inline FP pown(FP const x, int const n)
{
    switch (n)
    {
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
//                                            refinement redoes part of a step with it)
// k[D] is scratch the integrator keeps from one step to the next.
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
        template <class FP>                                                                           \
        static inline void init(kerr_black_hole<FP> const&, FP const*, FP const*, FP*) {}             \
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

// One accepted error-controlled step with the pair P (P::attempt is a generated RK_X_adaptive).
// k holds christoffel(x, v) on entry and on exit.  Standard controller: the next de is
// 0.9 * err^(-1/(q+1)) times this one, at most 5x larger, at least 5x smaller, and at most de0.
template <class FP, class P>
inline FP adaptive_advance(kerr_black_hole<FP> const& hole, FP* const __restrict__ x, FP* const __restrict__ v, FP* const __restrict__ k, FP& de)
{
    FP xn[D];
    FP vn[D];
    FP kn[D];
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
        template <class FP>                                                                           \
        static inline FP attempt(kerr_black_hole<FP> const& hole, FP const* x, FP const* v,           \
                                 FP const* kv0, FP de, FP* xn, FP* vn, FP* kvn)                       \
        {                                                                                             \
            return f(hole, x, v, kv0, de, xn, vn, kvn);                                               \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void init(kerr_black_hole<FP> const& hole, FP const* x, FP const* v, FP* k)     \
        {                                                                                             \
            christoffel(hole, x, v, k);                                                               \
        }                                                                                             \
        template <class FP>                                                                           \
        static inline void fixed_step(kerr_black_hole<FP> const& hole, FP* const __restrict__ x,      \
                                      FP* const __restrict__ v, FP* const __restrict__ k, FP h)       \
        {                                                                                             \
            FP xn[D], vn[D], kn[D];                                                                   \
            f(hole, x, v, k, h, xn, vn, kn);                                                          \
            for (int i = 0; i < D; ++i)                                                               \
            {                                                                                         \
                x[i] = xn[i];                                                                         \
                v[i] = vn[i];                                                                         \
            }                                                                                         \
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

// The 4-velocity of the ray through pixel (i, j).
//
// Zoom: the full image is a virtual screen of SZELESregi x MAGASregi pixels; the rendered
// SZELES x MAGAS frame shows its columns ikezd..iveg (and the rows from jkezd down, in the same
// aspect ratio).  Without zoom SZELESregi = iveg = SZELES and ikezd = jkezd = 0.
// The direction is built in flat space (screen at distance kepernyo_tav, height kepernyo_high),
// rotated by the axis-angle vector Omega, and then turned into a Kerr 4-velocity at the camera.
template <class FP>
inline void initial_velocity(uint64_t const i, uint64_t const j, kerr_black_hole<FP> const& hole, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, FP* const v)
{
    // flat-space direction (the screen-plane arithmetic is partly in double, as it always was)
    double const xs = hole.kepernyo_tav;
    double const high = hole.kepernyo_high;
    FP const SZELES = FP(int(hole.SZELES));
    FP const ir = FP(ikezd) + (FP(i) / SZELES) * (FP(iveg) - FP(ikezd));
    FP const jr = FP(jkezd) + (FP(j) / SZELES) * (FP(iveg) - FP(ikezd));   // SZELES/MAGAS = (iveg-ikezd)/(jveg-jkezd)
    FP const ys = (high / MAGASregi) * (FP(MAGASregi) / 2 - jr);
    FP const zs = (high / MAGASregi) * (ir - FP(SZELESregi) / 2);
    FP const norm = sqrt(xs * xs + ys * ys + zs * zs);
    FP x[D] = {FP(1.0), FP(xs / norm), ys / norm, zs / norm};

    // rotation by angle phi = |Omega| around u = Omega / |Omega|
    FP const phi = sqrt(hole.Omega_1 * hole.Omega_1 + hole.Omega_2 * hole.Omega_2 + hole.Omega_3 * hole.Omega_3);
    FP u[D - 1] = {hole.Omega_1 / phi, hole.Omega_2 / phi, hole.Omega_3 / phi};
    if (phi == 0.0)
    {
        u[0] = 1.0;
        u[1] = 0.0;
        u[2] = 0.0;
    }
    // NOTE: the (2,1) and (2,3) entries do not match the Rodrigues formula (the sin term sits inside
    // the (1-cos) bracket).  Harmless for the Omega main uses, (0, pi, 0), where u[0] = u[2] = 0.
    FP const x1 = (cos(phi) + u[0] * u[0] * (1 - cos(phi))) * x[1] + (u[0] * u[1] * (1 - cos(phi)) - u[2] * sin(phi)) * x[2] + (u[0] * u[2] * (1 - cos(phi)) + u[1] * sin(phi)) * x[3];
    FP const x2 = (u[0] * u[1] * (1 - cos(phi) + u[2] * sin(phi))) * x[1] + (cos(phi) + u[1] * u[1] * (1 - cos(phi))) * x[2] + (u[1] * u[2] * (1 - cos(phi) + u[0] * sin(phi))) * x[3];
    FP const x3 = (u[0] * u[2] * (1 - cos(phi)) - u[1] * sin(phi)) * x[1] + (u[1] * u[2] * (1 - cos(phi)) + u[0] * sin(phi)) * x[2] + (cos(phi) + u[2] * u[2] * (1 - cos(phi))) * x[3];
    x[1] = x1;
    x[2] = x2;
    x[3] = x3;

    // flat (t, x, y, z) -> Kerr (t, r, theta, phi) components at the camera position
    FP const r_0 = hole.r_0;
    FP const theta_0 = hole.theta_0;
    FP const a = hole.a;
    FP const delta = r_0 * r_0 - 4 * hole.rs * r_0 + a * a + hole.Q * hole.Q;   // NOTE: Kerr-Newman Delta has rs*r, not 4*rs*r
    FP const rho = sqrt(r_0 * r_0 + a * a * cos(theta_0) * cos(theta_0));
    FP const rho2 = a * a * cos(theta_0) * cos(theta_0) + r_0 * r_0;

    v[0] = x[0] * (a * a + r_0 * r_0) * rho / (rho2 * sqrt(delta)) + x[3] * a * rho / (sqrt(delta) * rho2);
    v[1] = sqrt(delta) / rho * x[1];
    v[2] = x[2] / rho;
    v[3] = x[0] * a * rho * sin(theta_0) / rho2 + x[3] * rho / (sin(theta_0) * (r_0 * r_0 + a * a * cos(theta_0) * cos(theta_0)));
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
    FP k[D] = {k0[0], k0[1], k0[2], k0[3]};
    RK::fixed_step(hole, x, v, k, h_cross);
    FP const dl = (fel_pi - x[2]) / v[2];   // affine length still to go to theta = pi/2
    FP const r = x[1] + v[1] * dl;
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
inline void fold_pole(FP* const __restrict__ x, FP* const __restrict__ v, FP* const __restrict__ k)
{
    FP const pi = FP(3.1415926535897932384626433832795);
    if (x[2] < 0 || x[2] > pi)
    {
        x[2] = x[2] < 0 ? -x[2] : 2 * pi - x[2];
        x[3] += pi;
        v[2] = -v[2];
        k[2] = -k[2];
    }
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
    FP k[D] = {0, 0, 0, 0};   // integrator scratch, see "Integrators"
    RK::init(hole, x, v, k);

    ray_result<FP> res = {RAY_TIMEOUT, 0, 0, 0};
    while (res.steps < max_steps)
    {
        FP const x_le[D] = {x[0], x[1], x[2], x[3]};   // state before the step, for the disk test
        FP const v_le[D] = {v[0], v[1], v[2], v[3]};
        FP const k_le[D] = {k[0], k[1], k[2], k[3]};
        FP const de_le = RK::advance(hole, x, v, k, de);
        ++res.steps;

        FP s_hit, r_hit;
        int const oldal = equator_crossing(x_le, v_le, x, v, de_le, s_hit, r_hit);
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
        fold_pole(x, v, k);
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

// The kernel: one ray per pixel.  szin[i * MAGAS + j] (column-major) gets the disk radius at the
// hit for disk pixels, 0 for rays that fall in or escape, and -1 for nan / inf / out of steps.
// Zoom arguments: see initial_velocity().
template <class FP, class RK = default_integrator_t<FP>>
inline void ray_step_T(FP* const szin, uint64_t const SZELES, uint64_t const MAGAS, FP const* const xd, FP const* const Omega, FP const a, FP const Q, FP const rs, FP const errormax, FP const de0, FP const kepernyo_high, FP const kepernyo_tav, FP const sugar_ki, FP const gyuru_sugar_kicsi, FP const gyuru_sugar_nagy, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg)
{
    kerr_black_hole<FP> const hole(SZELES, MAGAS, xd, Omega, a, Q, rs, errormax, de0, kepernyo_high, kepernyo_tav, sugar_ki, gyuru_sugar_kicsi, gyuru_sugar_nagy);
    int64_t const max_steps = step_budget(errormax, de0, sugar_ki);

#pragma acc parallel loop collapse(2) copyout(szin[0:SZELES*MAGAS])
    for (uint64_t j = 0; j < MAGAS; j++)
    {
        for (uint64_t i = 0; i < SZELES; i++)
        {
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
}

#endif // CUDA_RAY_H
