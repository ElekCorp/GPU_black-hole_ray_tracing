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
#include "rk_generated.h"

template <class FP>
using kernel_fn = void (*)(FP* const, uint64_t const, uint64_t const, FP const* const, FP const* const, FP const, FP const,
                           FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const,
                           uint64_t const, uint64_t const, uint64_t const, uint64_t const, uint64_t const);

// Every benchmarked method, in report order: the hand-written ones in cuda_ray.h first, then
// rk_generated.h.  M(f) is called once per method.
#define BENCH_METHODS(M) M(RK6) M(RK38) RK_GENERATED_METHODS(M)

// ---------------------------------------------------------------------------------------------
// Outcome-recording twin of ray_step_T, for bench_zoom.cpp.
//
// ray_step_T writes 0 both for a ray that falls into the hole and for one that escapes, so it
// cannot see the shadow edge, which is where the zoom benchmark looks.  This kernel steps each ray
// exactly as ray_step_T does (same launch, same step(), same disk_metszes / gomb_be / gomb_ki /
// nan / timeout tests, in the same order) and records, per pixel, 4 values in out[4*n .. 4*n+3]:
//   code  : 0 captured, 1 escaped, 2 / 3 disk hit from either side, -1 nan/inf, -2 step budget
//   a, b  : disk: interpolated r and phi at the crossing; escaped: theta and phi where the ray
//           left the sugar_ki sphere; otherwise 0
//   steps : number of integration steps taken
// max_steps > 0 replaces the step_budget() limit, to measure how many steps rays really need.
// Keep it in step with ray_step_T in cuda_ray.h.
enum BenchOutcome
{
    BENCH_CAPTURED = 0,
    BENCH_ESCAPED = 1,
    BENCH_DISK_A = 2,
    BENCH_DISK_B = 3,
    BENCH_NONFINITE = -1,
    BENCH_TIMEOUT = -2
};

template <class FP>
using outcome_kernel_fn = void (*)(FP* const, uint64_t const, uint64_t const, FP const* const, FP const* const, FP const,
                                   FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const,
                                   uint64_t const, uint64_t const, uint64_t const, uint64_t const, uint64_t const, int64_t const);

template <class FP, class RK>
inline void ray_outcome_T(FP* const out, uint64_t const SZELES, uint64_t const MAGAS, FP const* const xd, FP const* const Omega, FP const a, FP const Q, FP const rs, FP const errormax, FP const de0, FP const kepernyo_high, FP const kepernyo_tav, FP const sugar_ki_in, FP const gyuru_sugar_kicsi, FP const gyuru_sugar_nagy, uint64_t const SZELESregi, uint64_t const MAGASregi, uint64_t const ikezd, uint64_t const jkezd, uint64_t const iveg, int64_t const max_steps)
{
    kerr_black_hole<FP> hole(SZELES, MAGAS, xd, Omega, a, Q, rs, errormax, de0, kepernyo_high, kepernyo_tav, sugar_ki_in, gyuru_sugar_kicsi, gyuru_sugar_nagy);
    int64_t const idokorlat_max = max_steps > 0 ? max_steps : step_budget(errormax, de0, hole.sugar_ki);

#pragma acc data copyin(xd[0:4], Omega[0:4]) copyout(out[0:4 * SZELES * MAGAS])
    {
#pragma acc parallel loop collapse(2)
        for (uint64_t j = 0; j < MAGAS; j++)
        {
            for (uint64_t i = 0; i < SZELES; i++)
            {
                FP x[D] = {hole.t_0, hole.r_0, hole.theta_0, hole.phi_0};
                FP v[D];
                FP x_le[D];
                FP v_le[D];
                FP de_le = de0;
                FP de = de0;

                for (int k = 0; k < D; ++k)
                {
                    v[k] = ijk_to_vec_zoom(i, j, k, hole, SZELESregi, MAGASregi, ikezd, jkezd, iveg);
                }
                for (int k = 0; k < D; ++k)
                {
                    x_le[k] = x[k];
                    v_le[k] = v[k];
                }
                de_le = de;
                step<FP, RK>(hole, x, v, de);

                FP sugar_be = 0;
                if ((rs * rs - 4 * (a * a + Q * Q)) > 0.0)
                {
                    sugar_be = (rs + sqrt(rs * rs - 4 * (a * a + Q * Q))) / 2 + 0.001;
                }
                FP const sugar_ki = hole.sugar_ki;
                FP const sugar_kicsi = hole.sugar_kicsi;
                FP const sugar_nagy = hole.sugar_nagy;

                FP code = 0, va = 0, vb = 0;
                int64_t idokorlat = 0;
                bool fut = true;
                while (fut)
                {
                    FP r_hit;
                    int const oldal = disk_metszes(sugar_kicsi, sugar_nagy, x_le, v_le, x, v, de_le, r_hit);
                    if (oldal != 0)
                    {
                        code = FP(oldal + 1); // 1 -> BENCH_DISK_A, 2 -> BENCH_DISK_B (a ?: of the enum here crashes nvc++ 26.3's device compiler)
                        va = r_hit;
                        vb = x[3];
                        fut = false;
                    }
                    else if (gomb_be(sugar_be, x))
                    {
                        code = BENCH_CAPTURED;
                        fut = false;
                    }
                    else if (gomb_ki(sugar_ki, x))
                    {
                        code = BENCH_ESCAPED;
                        va = x[2];
                        vb = x[3];
                        fut = false;
                    }
                    else if (isnan(x[0]) || isnan(x[1]) || isnan(x[2]) || isnan(x[3]) ||
                             isinf(x[0]) || isinf(x[1]) || isinf(x[2]) || isinf(x[3]))
                    {
                        code = BENCH_NONFINITE;
                        fut = false;
                    }

                    ++idokorlat;
                    if (fut && idokorlat >= idokorlat_max)
                    {
                        code = BENCH_TIMEOUT;
                        fut = false;
                    }

                    if (fut)
                    {
                        for (int k = 0; k < D; ++k)
                        {
                            x_le[k] = x[k];
                            v_le[k] = v[k];
                        }
                        de_le = de;
                        step<FP, RK>(hole, x, v, de);
                    }
                }

                uint64_t const n = 4 * (i * MAGAS + j);
                out[n + 0] = code;
                out[n + 1] = va;
                out[n + 2] = vb;
                out[n + 3] = FP(idokorlat);
            }
        }
    }
}

// Name of default_integrator_t<FP> (cuda_ray.h), the integrator main uses for FP.
template <class FP>
inline char const* default_name()
{
#define M(f) if (std::is_same<f##_integrator, default_integrator_t<FP>>::value) return #f;
    BENCH_METHODS(M)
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
