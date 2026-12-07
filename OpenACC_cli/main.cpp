// Renders one frame and writes it to web_images/kep_cli.dat (see cli_parser.h for the options).
#include <chrono>
#include <iostream>
#include <math.h>
#include <vector>

#include "black_hole.h"
#include "cli_parser.h"
#include "cuda_ray.h"
#include "szinsaver.h"

template <class FP>
static void render(Params const& p)
{
    // The camera is rotated by pi around the y axis.  Omega is the float value of pi in both
    // precisions, as it always was (changing it would shift every double image slightly).
    FP const x[D] = {FP(p.t_0), FP(p.r_0), FP(p.theta_0), FP(p.phi_0)};
    FP const Omega[D - 1] = {0, FP(float(asin(1) * 2)), 0};

    std::vector<FP> szin(p.SZELES * p.MAGAS);

    auto const begin = std::chrono::steady_clock::now();
    auto const kernel = p.hamiltonian ? &ray_step_T<FP, default_hamiltonian_integrator_t<FP>>
                                      : &ray_step_T<FP, default_integrator_t<FP>>;
    kernel(szin.data(), p.SZELES, p.MAGAS, x, Omega, FP(p.a), FP(p.Q), FP(p.rs), FP(p.errormax), FP(p.de0),
           FP(p.kepernyo_high), FP(p.kepernyo_tav), FP(p.sugar_ki), FP(p.gyuru_sugar_kicsi),
           FP(p.gyuru_sugar_nagy), p.kepernyoSZELES, p.kepernyoMAGAS, p.ikezd, p.jkezd, p.iveg);
    auto const end = std::chrono::steady_clock::now();
    std::cout << "Time difference = " << std::chrono::duration_cast<std::chrono::microseconds>(end - begin).count() / 1000000.0 << "[s]" << std::endl;

    datasaver_T<FP>(szin.data(), p.SZELES, p.MAGAS, "./web_images/kep_cli.dat");
}

int main(int argc, char* argv[])
{
    Params p;
    parse_args(argc, argv, p);

    if (p.kepernyoSZELES * p.MAGAS != p.kepernyoMAGAS * p.SZELES)
    {
        std::cout << "renderelendo kep es a kepernyo aranya nem azonos\n";   // frame and virtual screen aspect ratios differ
        return 1;
    }

    if (p.prec == Precession::Double)
    {
        render<double>(p);
    }
    else
    {
        render<float>(p);
    }
    return 0;
}
