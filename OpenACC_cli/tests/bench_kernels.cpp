// One shard of the benchmark's GPU kernels; see bench_common.h.  Built by the Makefile as
// bench_kernels_<k>.o with -DBENCH_SHARD=k -DBENCH_NSHARD=n: it instantiates ray_step_T for the
// methods whose index in BENCH_METHODS is k mod n, in float and double, and registers them.
#include "bench_common.h"

#ifndef BENCH_SHARD
#define BENCH_SHARD 0
#endif
#ifndef BENCH_NSHARD
#define BENCH_NSHARD 1
#endif

namespace
{
constexpr int bench_counter_base = __COUNTER__ + 1;

template <class FP>
void register_shard()
{
    auto& r = bench_registry<FP>();
    // __COUNTER__ gives each method its index.  The discarded branches of if constexpr inside
    // a template are not instantiated, so this object only compiles its own kernels.
#define M(f)                                                                                 \
    {                                                                                        \
        constexpr int i = __COUNTER__ - bench_counter_base;                                  \
        if constexpr (i % BENCH_NSHARD == BENCH_SHARD)                                       \
            r.push_back({#f, &ray_step_T<FP, f##_integrator>, &ray_outcome_T<FP, f##_integrator>, i}); \
    }
#define MQ(f, q) M(f)
    BENCH_METHODS(M, MQ)
#undef MQ
#undef M
}

struct Registrar
{
    Registrar()
    {
        register_shard<float>();
        register_shard<double>();
    }
} const registrar;
} // namespace
