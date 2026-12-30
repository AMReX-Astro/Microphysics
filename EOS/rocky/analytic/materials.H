#ifndef ROCKY_MATERIALS_H
#define ROCKY_MATERIALS_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::load_material(Real *ui, Real *z, Real *x)
{
    state.anes.bolts = 1.60207e-12;
    // Atomic weight and successive ionization energies for Z=8.
    constexpr Real levels8[] = {16.000e0,   1.3614e+01, 3.5108e+01, 5.4886e+01, 7.7394e+01,
                                1.1387e+02, 1.3808e+02, 7.3911e+02, 8.7112e+02};
    std::copy_n(levels8, 9, state.anes.eip + 35);
    // Atomic weight and successive ionization energies for Z=12.
    constexpr Real levels12[] = {24.313e0,   7.6440e+00, 1.5031e+01, 8.0120e+01, 1.0929e+02,
                                 1.4123e+02, 1.8649e+02, 2.2490e+02, 2.6596e+02, 3.2790e+02,
                                 3.6736e+02, 1.7612e+03, 1.9590e+03};
    std::copy_n(levels12, 13, state.anes.eip + 77);
    // Atomic weight and successive ionization energies for Z=14.
    constexpr Real levels14[] = {28.090e0,   8.1490e+00, 1.6340e+01, 3.3460e+01, 4.5130e+01,
                                 1.6673e+02, 2.0511e+02, 2.4641e+02, 3.0307e+02, 3.5096e+02,
                                 4.0130e+02, 4.7600e+02, 5.2320e+02, 2.4360e+03, 2.6660e+03};
    std::copy_n(levels14, 15, state.anes.eip + 104);
    // Atomic weight and successive ionization energies for Z=26.
    constexpr Real levels26[] = {55.849e0,   7.8700e+00, 1.6180e+01, 3.0643e+01, 5.7000e+01, 7.9000e+01,
                                 1.0300e+02, 1.3000e+02, 1.5100e+02, 2.3500e+02, 2.6200e+02, 2.9000e+02,
                                 3.3000e+02, 3.5500e+02, 3.9000e+02, 4.5700e+02, 4.8900e+02, 1.2660e+03,
                                 1.3540e+03, 1.4500e+03, 1.5830e+03, 1.6870e+03, 1.8370e+03, 1.9380e+03,
                                 2.0290e+03, 8.5990e+03, 9.2810e+03};
    std::copy_n(levels26, 27, state.anes.eip + 350);
    if (material == Material::forsterite) {
        constexpr Real values[] = {
            3,    4,   3.22,   298., 1.e6,  1.10E12, 0.65,  -1300., -1,     7.5,  1.70E11, 2163.,
            0.,   0.,  0.,     0.,   2.5,   0.0,     0.0,   0.0,    0.0,    0.0,  1.0E10,  0.935,
            0.,   0.,  0.3,    0.1,  0.2,   0.,      -0.82, 0.5,    0,      0.,   0.,      2,
            4.25, 2.0, 1.5E-8, 1,    2000., 1,       1.55,  1.35,   1.e-30, 1.e5, 0.,      0.};
        std::copy_n(values, 48, ui);
        z[0] = 8;
        x[0] = 0.571;
        z[1] = 12;
        x[1] = 0.286;
        z[2] = 14;
        x[2] = 0.143;
    } else {
        constexpr Real values[] = {
            2,   4,   7.51, 298., 1.e6, 1.51E12, 2.00,  -600.0, 0.,     1.5,  10.20E10, 1600.,
            0.,  0.0, 0.0,  0.0,  0,    0,       0,     0,      0,      0,    2.47E9,   0.962,
            1.0, 0.,  0.3,  0.1,  0.2,  0.0,     -0.75, 0.5,    0,      0.,   0.,       0,
            0,   0,   0,    0,    0.,   0,       0,     1.33,   1.e-20, 1.e5, 0,        0};
        std::copy_n(values, 48, ui);
        z[0] = 26;
        x[0] = 0.85;
        z[1] = 14;
        x[1] = 0.15;
    }
}
} // namespace rocky
#endif
