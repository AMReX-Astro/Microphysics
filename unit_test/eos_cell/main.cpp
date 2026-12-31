#include <iostream>

#include <extern_parameters.H>
#include <eos.H>
#include <network.H>
#include <eos_cell.H>
#include <unit_test.H>

int main(int argc, char *argv[]) {

  amrex::Initialize(argc, argv);

  std::cout << "calling the EOS on a single zone state..." << std::endl;

  init_unit_test();

  // C++ EOS initialization (must be done after init_extern_parameters)
  init_unit_test_eos();

  // C++ Network, RHS, screening, rates initialization
  network_init();

  eos_cell_c();

  amrex::Finalize();
}
