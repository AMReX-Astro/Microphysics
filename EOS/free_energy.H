#ifndef MICROPHYSICS_FREE_ENERGY_H
#define MICROPHYSICS_FREE_ENERGY_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>

// Specific Helmholtz free energy in erg/g and derivatives at fixed composition.
struct free_energy_t {
    amrex::Real f, dfdr, dfdT, d2fdr2, d2fdrdT, d2fdT2;

    AMREX_GPU_HOST_DEVICE
    free_energy_t operator+ (const free_energy_t& b) const {
        return {f + b.f, dfdr + b.dfdr, dfdT + b.dfdT,
                d2fdr2 + b.d2fdr2, d2fdrdT + b.d2fdrdT, d2fdT2 + b.d2fdT2};
    }

    AMREX_GPU_HOST_DEVICE
    friend free_energy_t operator* (const free_energy_t& a, const free_energy_t& b) {
        // Second-order product rule for density- and temperature-dependent weights.
        return {a.f * b.f,
                a.dfdr * b.f + a.f * b.dfdr,
                a.dfdT * b.f + a.f * b.dfdT,
                a.d2fdr2 * b.f + 2 * a.dfdr * b.dfdr + a.f * b.d2fdr2,
                a.d2fdrdT * b.f + a.dfdr * b.dfdT + a.dfdT * b.dfdr + a.f * b.d2fdrdT,
                a.d2fdT2 * b.f + 2 * a.dfdT * b.dfdT + a.f * b.d2fdT2};
    }

    AMREX_GPU_HOST_DEVICE
    friend free_energy_t operator* (amrex::Real x, const free_energy_t& a) {
        return {x*a.f, x*a.dfdr, x*a.dfdT, x*a.d2fdr2, x*a.d2fdrdT, x*a.d2fdT2};
    }
};

#endif
