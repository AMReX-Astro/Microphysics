#ifndef actual_opacity_H
#define actual_opacity_H

#include <AMReX.H>

#include <extern_parameters.H>

AMREX_INLINE
void actual_opacity_init () {}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_opacity (amrex::Real& kp, amrex::Real& kr,
                     amrex::Real rho, amrex::Real temp, amrex::Real rhoYe, amrex::Real nu,
                     bool get_Planck_mean, bool get_Rosseland_mean)
{
    amrex::Real nup_kpp = std::pow(nu, opacity_rp::kappa_p_exp_p());
    amrex::Real nup_kpr = std::pow(nu, opacity_rp::kappa_r_exp_p());
    amrex::Real nup_kps = std::pow(nu, opacity_rp::scatter_exp_p());

    amrex::Real teff = amrex::max(temp, 1.0e-50_rt);
    teff = teff + opacity_rp::rad_temp_floor() * std::exp(-teff / (opacity_rp::rad_temp_floor() + 1.e-50_rt));

    amrex::Real ks = opacity_rp::const_scatter() * std::pow(rho, opacity_rp::scatter_exp_m()) * std::pow(teff, -opacity_rp::scatter_exp_n()) * nup_kps;

    if (get_Planck_mean) {
#ifndef AMREX_USE_GPU
        if (opacity_rp::const_kappa_p() < 0.0_rt) {
            amrex::Error("Must set Planck opacity constant");
        }
#endif
        kp = opacity_rp::const_kappa_p() * std::pow(rho, opacity_rp::kappa_p_exp_m()) * std::pow(teff, -opacity_rp::kappa_p_exp_n()) * nup_kpp;
    }

    if (get_Rosseland_mean) {
#ifndef AMREX_USE_GPU
        if (opacity_rp::const_kappa_r() < 0.0_rt) {
            amrex::Error("Must set Rosseland opacity constant");
        }
#endif
        kr = opacity_rp::const_kappa_r() * std::pow(rho, opacity_rp::kappa_r_exp_m()) * std::pow(teff, -opacity_rp::kappa_r_exp_n()) * nup_kpr;
        kr = amrex::max(kr + ks, opacity_rp::kappa_floor());
    }
}

#endif
