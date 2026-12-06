#ifndef BLACK_HOLE_H
#define BLACK_HOLE_H

#include <math.h>
#include <stdint.h>

#define D 4   // spacetime dimensions; coordinates are (t, r, theta, phi)

// Everything a ray needs to know about the scene: the Kerr-Newman hole, the camera, the disk and
// the integration settings.  Built on the host and copied to the GPU by the kernel.
template <class FP>
class kerr_black_hole
{
public:
    uint64_t SZELES;   // rendered frame width, pixels
    uint64_t MAGAS;    // rendered frame height, pixels

    FP errormax;       // allowed local error per step (step_error() in cuda_ray.h)
    FP de0;            // largest step

    FP rs;             // Schwarzschild radius, 2M
    FP a;              // spin
    FP Q;              // charge

    FP t_0;            // camera position
    FP r_0;
    FP theta_0;        // must not be 0
    FP phi_0;

    FP kepernyo_high;  // screen height
    FP kepernyo_tav;   // screen distance

    FP sugar_be;       // a ray that gets inside this radius has fallen in (outer horizon + 0.001)
    FP sugar_ki;       // a ray that gets outside this radius has escaped
    FP sugar_kicsi;    // disk inner radius
    FP sugar_nagy;     // disk outer radius

    FP Omega_1;        // camera rotation, axis-angle vector
    FP Omega_2;
    FP Omega_3;

    kerr_black_hole(uint64_t const SZELES, uint64_t const MAGAS, FP const* const x, FP const* const Omega, FP const a, FP const Q, FP const rs, FP const errormax, FP const de0, FP const kepernyo_high, FP const kepernyo_tav, FP const sugar_ki, FP const gyuru_sugar_kicsi, FP const gyuru_sugar_nagy)
        : SZELES(SZELES), MAGAS(MAGAS), errormax(errormax), de0(de0), rs(rs), a(a), Q(Q),
          t_0(x[0]), r_0(x[1]), theta_0(x[2]), phi_0(x[3]),
          kepernyo_high(kepernyo_high), kepernyo_tav(kepernyo_tav),
          sugar_be(0), sugar_ki(sugar_ki), sugar_kicsi(gyuru_sugar_kicsi), sugar_nagy(gyuru_sugar_nagy),
          Omega_1(Omega[0]), Omega_2(Omega[1]), Omega_3(Omega[2])
    {
        if ((rs * rs - 4 * (a * a + Q * Q)) > 0.0)   // no horizon (naked singularity): sugar_be stays 0
        {
            sugar_be = (rs + sqrt(rs * rs - 4 * (a * a + Q * Q))) / 2 + 0.001;
        }
    }
};

#endif // BLACK_HOLE_H
