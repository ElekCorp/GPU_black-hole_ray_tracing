// Renders the same frame as `./main` with no arguments (same Params defaults, same
// ray_step_T kernel), once per integrator, and times each one.
//
// Integrators: the hand-written RK6 (main's default) and RK38 from cuda_ray.h, plus every
// function in rk_generated.h (regenerate with `python tools/gen_integrator.py --all
// -o OpenACC_cli/rk_generated.h`).  The integrator is a template argument of ray_step_T, so
// each one gets its own GPU kernel with the call inlined, as in main.
//
// Accuracy is reported against RK_PD8 (8th order) at the same settings, so it measures
// integrator error only.  Hit detection error is not measured, since it does not depend on the method.
//
// Build & run (in OpenACC_cli/):  make bench_integrators && ./bench_integrators
// Options: everything main accepts (--double, --errormax 1e-5, --SZELES 1280 --MAGAS 640, ...),
// plus  --reps N  (timed runs per method, default 5; the median is reported)
//       --only STR (run only methods whose name contains STR; RK_PD8 always runs as reference)
//       --save DIR (write each frame as DIR/<method>.dat in main's kep_cli.dat format)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "black_hole.h"
#include "cuda_ray.h"
#include "rk_generated.h"
#include "cli_parser.h"
#include "szinsaver.h"

template <class FP>
using kernel_fn = void (*)(FP* const, uint64_t const, uint64_t const, FP const* const, FP const* const, FP const, FP const,
                           FP const, FP const, FP const, FP const, FP const, FP const, FP const, FP const,
                           uint64_t const, uint64_t const, uint64_t const, uint64_t const, uint64_t const);

#define X(f) RK_INTEGRATOR(f)
RK_GENERATED_METHODS(X)
#undef X

template <class FP>
struct Method
{
    char const* name;
    kernel_fn<FP> kernel;
};

template <class FP>
std::vector<Method<FP>> all_methods()
{
    std::vector<Method<FP>> m = {
        {"RK6 (main default)", &ray_step_T<FP, RK6_integrator>},
        {"RK38", &ray_step_T<FP, RK38_integrator>},
    };
#define X(f) m.push_back({#f, &ray_step_T<FP, f##_integrator>});
    RK_GENERATED_METHODS(X)
#undef X
    return m;
}

// Same inputs main.cpp builds before calling makeframe_T.
template <class FP>
struct Frame
{
    Params const& p;
    FP x[D];
    FP Omega[D];   // main passes a D-1 array but the kernel copies in 4 values; pad with 0

    explicit Frame(Params const& p_)
        : p(p_), x{FP(p.t_0), FP(p.r_0), FP(p.theta_0), FP(p.phi_0)}, Omega{0, FP(asin(1.0) * 2), 0, 0} {}

    void render(kernel_fn<FP> k, FP* img) const
    {
        k(img, p.SZELES, p.MAGAS, x, Omega, FP(p.a), FP(p.Q), FP(p.rs), FP(p.errormax), FP(p.de0), FP(p.kepernyo_high),
          FP(p.kepernyo_tav), FP(p.sugar_ki), FP(p.gyuru_sugar_kicsi), FP(p.gyuru_sugar_nagy), p.kepernyoSZELES,
          p.kepernyoMAGAS, p.ikezd, p.jkezd, p.iveg);
    }
};

struct Result
{
    std::string name;
    double t_med, t_min;
    double mismatch;   // fraction of pixels whose outcome (hole/escape, disk, error) differs from the reference
    double disk_err;   // mean |r - r_ref| / r_ref over pixels where both hit the disk
    double errors;     // fraction of pixels that ended as nan/inf/timeout
};

// Pixel values written by ray_step_T: 0 hole/escape, -1 nan/inf/timeout, otherwise the disk radius.
static int outcome(float v) { return v > 0 ? 2 : (v < 0 ? 1 : 0); }

template <class FP>
static void compare(std::vector<FP> const& img, std::vector<FP> const& ref, Result& r)
{
    size_t mis = 0, both = 0, err = 0;
    double dr = 0;
    for (size_t i = 0; i < img.size(); ++i)
    {
        int a = outcome(float(img[i])), b = outcome(float(ref[i]));
        mis += a != b;
        err += a == 1;
        if (a == 2 && b == 2)
        {
            ++both;
            dr += std::fabs(double(img[i]) - double(ref[i])) / double(ref[i]);
        }
    }
    r.mismatch = double(mis) / img.size();
    r.errors = double(err) / img.size();
    r.disk_err = both ? dr / both : 0;
}

template <class FP>
static int run(Params const& p, int reps, char const* only, char const* save)
{
    Frame<FP> const f(p);
    size_t const n = p.SZELES * p.MAGAS;
    std::vector<FP> img(n), ref(n);

    std::printf("frame %llux%llu, %s, errormax %g, de0 %g, a %g, Q %g, %d timed runs per method (median)\n",
                (unsigned long long)p.SZELES, (unsigned long long)p.MAGAS, sizeof(FP) == 8 ? "double" : "float",
                p.errormax, p.de0, p.a, p.Q, reps);

    // Reference (also absorbs the one-time GPU context start-up).
    f.render(&ray_step_T<FP, RK_PD8_integrator>, ref.data());
    f.render(&ray_step_T<FP, RK_PD8_integrator>, ref.data());

    std::vector<Result> res;
    for (auto const& m : all_methods<FP>())
    {
        if (only && !std::strstr(m.name, only) && std::strcmp(m.name, "RK_PD8") != 0)
            continue;
        f.render(m.kernel, img.data());   // warm-up: first launch of this kernel
        std::vector<double> t;
        for (int r = 0; r < reps; ++r)
        {
            auto b = std::chrono::steady_clock::now();
            f.render(m.kernel, img.data());
            auto e = std::chrono::steady_clock::now();
            t.push_back(std::chrono::duration<double>(e - b).count());
        }
        std::sort(t.begin(), t.end());
        Result r{m.name, t[t.size() / 2], t[0], 0, 0, 0};
        compare(img, ref, r);
        res.push_back(r);
        if (save)
        {
            std::string file = std::string(save) + "/" + std::string(m.name).substr(0, std::string(m.name).find(' ')) + ".dat";
            datasaver_T<FP>(img.data(), p.SZELES, p.MAGAS, file);
        }
        std::fprintf(stderr, "  %-20s %8.4f s\n", m.name, r.t_med);
    }

    double t_default = 0;
    for (auto const& r : res)
        if (r.name.rfind("RK6", 0) == 0) t_default = r.t_med;
    std::sort(res.begin(), res.end(), [](Result const& a, Result const& b) { return a.t_med < b.t_med; });

    std::printf("\n%-4s %-20s %10s %10s %9s | %12s %12s %9s\n", "rank", "method", "median s", "min s",
                t_default > 0 ? "vs RK6" : "", "mismatch %", "disk |dr|/r", "error %");
    std::printf("%-4s %-20s %10s %10s %9s | %36s\n", "", "", "", "", "", "(vs RK_PD8 at the same settings)");
    int rank = 0;
    for (auto const& r : res)
    {
        std::printf("%-4d %-20s %10.4f %10.4f ", ++rank, r.name.c_str(), r.t_med, r.t_min);
        if (t_default > 0) std::printf("%8.2fx", r.t_med / t_default); else std::printf("%9s", "");
        std::printf(" | %12.4f %12.2e %9.3f\n", 100 * r.mismatch, r.disk_err, 100 * r.errors);
    }
    return 0;
}

int main(int argc, char* argv[])
{
    Params p;
    parse_args(argc, argv, p);   // no arguments -> exactly main's defaults
    int reps = 5;
    char const* only = nullptr;
    char const* save = nullptr;
    for (int i = 1; i + 1 < argc; ++i)
    {
        if (!std::strcmp(argv[i], "--reps")) reps = std::max(1, std::atoi(argv[++i]));
        else if (!std::strcmp(argv[i], "--only")) only = argv[++i];
        else if (!std::strcmp(argv[i], "--save")) save = argv[++i];
    }
    return p.prec == Precession::Double ? run<double>(p, reps, only, save) : run<float>(p, reps, only, save);
}
