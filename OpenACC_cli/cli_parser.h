#pragma once

#include <cstdint>
#include <charconv>
#include <cstring>
#include <string>
#include <unordered_map>

// Default --errormax per precision (with the default integrators in cuda_ray.h, see the
// default_integrator comment there for how they were chosen).
// errormax is the allowed local error of one integration step (relative, see step_error()).
constexpr double ERRORMAX_DEFAULT_F32 = 3e-5;
constexpr double ERRORMAX_DEFAULT_F64 = 3e-9;
// The same for --hamiltonian (default_hamiltonian_integrator in cuda_ray.h).  Its error norm is on
// (x, p) instead of (x, v), and it needs a ~100-1000x smaller errormax for the same image accuracy.
constexpr double ERRORMAX_DEFAULT_HAM_F32 = 3e-6;
constexpr double ERRORMAX_DEFAULT_HAM_F64 = 1e-11;

enum class Precession
{
    Float,
    Double
};

struct Params {
    Precession prec = Precession::Float;
    bool hamiltonian = false;   // --hamiltonian: integrate (x, p) with hamiltonian() instead of (x, v)
    uint64_t kepernyoSZELES = 10240;
    uint64_t kepernyoMAGAS  = 5120;
    uint64_t SZELES = 640;
    uint64_t MAGAS  = 320;

    uint64_t ikezd = 0;
    uint64_t jkezd = 0;
    uint64_t iveg = 0;

    double errormax = 0;   // 0: the precision's default, ERRORMAX_DEFAULT_F32 / _F64 (set by parse_args)
    double de0 = 0.01f;
    double rs = 0.05f;
    double delta_a = 0.0001f;
    double a = 0.0f;
    double Q = 0.0f;

    double t_0 = 0.0f;
    double r_0 = 1.0f;
    double theta_0 = 1.57f + 0.06f;
    double phi_0 = 0.0f;

    double kepernyo_high = 0.5f;
    double kepernyo_tav  = 0.75f;

    double sugar_ki = 1.01f;
    double gyuru_sugar_kicsi = 0.1f;
    double gyuru_sugar_nagy  = 0.5f;
};

void parse_args(int argc, char* argv[], Params& p);
