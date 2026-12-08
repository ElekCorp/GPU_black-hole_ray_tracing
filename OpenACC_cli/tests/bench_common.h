// Shared between bench_integrators.cpp (the harness) and bench_kernels.cpp (the GPU kernels).
//
// Each integrator is its own ray_step_T<FP, RK> instantiation, i.e. its own GPU kernel, and
// compiling ~110 integrators x 2 precisions in one translation unit takes several minutes.
// So bench_kernels.cpp is compiled BENCH_NSHARD times (bench_kernels_<k>.o, k = BENCH_SHARD),
// each object instantiating every BENCH_NSHARD-th method, and make builds them in parallel.
// The objects add their kernels to bench_registry<FP>() during static initialisation.
#ifndef BENCH_COMMON_H
#define BENCH_COMMON_H

#include <type_traits>
#include <vector>

#include "black_hole.h"
#include "cuda_ray.h"

template <class FP>
using kernel_fn = void (*)(FP* const, uint64_t const, uint64_t const, FP const* const, FP const* const, FP const, FP const,
                           FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const,
                           uint64_t const, uint64_t const, uint64_t const, uint64_t const, uint64_t const);

// Every benchmarked method, in report order (rk_generated.h): the fixed-weight ones, then the
// error-controlled ones.  M(f) is called once per method; MQ(f, q) must be defined as M(f).
#define BENCH_METHODS(M, MQ) RK_GENERATED_METHODS(M) RK_ADAPTIVE_METHODS(MQ) RK_HAMILTONIAN_METHODS(MQ)

// Outcome-recording kernel, for bench_zoom.cpp.
//
// ray_step_T writes 0 both for a ray that falls into the hole and for one that escapes, so it
// cannot see the shadow edge, which is where the zoom benchmark looks.  This kernel runs the same
// trace_ray() (cuda_ray.h) and records, per pixel, 4 values in out[4*n .. 4*n+3]:
//   outcome, a, b, steps   (see ray_result)
// max_steps > 0 replaces the step_budget() limit, to measure how many steps rays really need.
template <class FP>
using outcome_kernel_fn = void (*)(FP* const, uint64_t const, uint64_t const, FP const* const, FP const* const, FP const,
                                   FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const,
                                   uint64_t const, uint64_t const, uint64_t const, uint64_t const, uint64_t const, int64_t const);

// Pixel-to-thread mapping of ray_outcome_T, set by bench_zoom --tile WxH.  Default: the
// production TILE_W x TILE_H tiles (cuda_ray.h).  0 x 0: the old mapping, collapse(2) with i
// fastest, so a warp is 32 neighbouring pixels of one row.
inline uint64_t bench_tile_w = TILE_W;
inline uint64_t bench_tile_h = TILE_H;

template <class FP, class RK>
inline void outcome_pixel(FP* const out, kerr_black_hole<FP> const& hole, uint64_t const i, uint64_t const j, uint64_t const MAGAS, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, int64_t const limit)
{
    ray_result<FP> const r = trace_ray<FP, RK>(hole, i, j, SZELESregi, MAGASregi, ikezd, jkezd, iveg, limit);
    uint64_t const n = 4 * (i * MAGAS + j);
    out[n + 0] = FP(r.outcome);
    out[n + 1] = r.a;
    out[n + 2] = r.b;
    out[n + 3] = FP(r.steps);
}

template <class FP, class RK>
inline void ray_outcome_T(FP* const out, uint64_t const SZELES, uint64_t const MAGAS, FP const* const xd, FP const* const Omega, FP const a, FP const Q, FP const rs, FP const errormax, FP const de0, FP const kepernyo_high, FP const kepernyo_tav, FP const sugar_ki, FP const gyuru_sugar_kicsi, FP const gyuru_sugar_nagy, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, int64_t const max_steps)
{
    kerr_black_hole<FP> const hole(SZELES, MAGAS, xd, Omega, a, Q, rs, errormax, de0, kepernyo_high, kepernyo_tav, sugar_ki, gyuru_sugar_kicsi, gyuru_sugar_nagy);
    int64_t const limit = max_steps > 0 ? max_steps : step_budget(errormax, de0, sugar_ki);
    uint64_t const TW = bench_tile_w, TH = bench_tile_h;

    if (TW == 0 || TH == 0)
    {
#pragma acc parallel loop collapse(2) copyout(out[0:4 * SZELES * MAGAS])
        for (uint64_t j = 0; j < MAGAS; j++)
        {
            for (uint64_t i = 0; i < SZELES; i++)
            {
                outcome_pixel<FP, RK>(out, hole, i, j, MAGAS, SZELESregi, MAGASregi, ikezd, jkezd, iveg, limit);
            }
        }
    }
    else
    {
        uint64_t const nk = tile_count(SZELES, MAGAS, TW, TH);
#pragma acc parallel loop copyout(out[0:4 * SZELES * MAGAS])
        for (uint64_t k = 0; k < nk; k++)
        {
            uint64_t i, j;
            if (tile_pixel(k, SZELES, MAGAS, TW, TH, i, j))
            {
                outcome_pixel<FP, RK>(out, hole, i, j, MAGAS, SZELESregi, MAGASregi, ikezd, jkezd, iveg, limit);
            }
        }
    }
}

// Name of default_integrator_t<FP> (cuda_ray.h), the integrator main uses for FP.
template <class FP>
inline char const* default_name()
{
#define M(f) if (std::is_same<f##_integrator, default_integrator_t<FP>>::value) return #f;
#define MQ(f, q) M(f)
    BENCH_METHODS(M, MQ)
#undef MQ
#undef M
    return "?";
}

template <class FP>
struct Method
{
    char const* name;
    kernel_fn<FP> kernel;          // ray_step_T<FP, RK>, the production kernel
    outcome_kernel_fn<FP> outcome; // ray_outcome_T<FP, RK>, for bench_zoom
    int index;   // position in BENCH_METHODS, to list methods in a fixed order
};

// Filled by the bench_kernels_<k>.o objects before main() runs.
template <class FP>
inline std::vector<Method<FP>>& bench_registry()
{
    static std::vector<Method<FP>> r;
    return r;
}

#endif // BENCH_COMMON_H
