#include <extern_parameters.H>
#include <unit_test.H>
#include <test_autodiff_arrays.H>

int main(int argc, char *argv[]) {

  amrex::Initialize(argc, argv);

  init_unit_test();

  test_autodiff_arrays();

  amrex::Finalize();
}
