#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

using namespace amrex;

#include <screening_derivs.H>
#include <AMReX_buildInfo.H>

#include <network.H>
#include <eos.H>
#include <screen.H>

#include <cmath>
#include <unit_test.H>

void main_main ()
{

    // do the runtime parameter initializations and microphysics inits
    if (ParallelDescriptor::IOProcessor()) {
      std::cout << "reading extern runtime parameters ..." << std::endl;
    }

    init_unit_test();

    init_unit_test_eos();

    network_init();

    screening_init();

    test_screening_derivatives();
}


int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);

    main_main();

    amrex::Finalize();
    return 0;
}
