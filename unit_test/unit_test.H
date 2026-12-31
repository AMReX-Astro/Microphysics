#ifndef UNIT_TEST_H
#define UNIT_TEST_H

#include <extern_parameters.H>
#include <eos.H>

void write_job_info(const std::string& dir);

AMREX_INLINE
extern_t
init_unit_test() {

    // now sync with C++ and read in the C++ parameters
    auto params = init_extern_parameters();
    return params;

}
AMREX_INLINE
void init_unit_test_eos ()
{
    auto temp_floor = unit_test_rp::small_temp();
    auto dens_floor = unit_test_rp::small_dens();
    eos_init(temp_floor, dens_floor);
    unit_test_rp::set_small_temp(temp_floor);
    unit_test_rp::set_small_dens(dens_floor);
}

#endif
