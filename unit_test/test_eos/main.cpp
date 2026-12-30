#include <AMReX_PlotFileUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_BCRec.H>


using namespace amrex;

#include <test_eos.H>
#include <test_free_energy.H>
#include <AMReX_buildInfo.H>

#include <network.H>
#include <eos.H>
#include <variables.H>
#include <react_util.H>

#include <cmath>
#include <unit_test.H>

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);

    test_free_energy::check();
    main_main();

    amrex::Finalize();
    return 0;
}

void main_main ()
{

    // AMREX_SPACEDIM: number of dimensions
    int n_cell, max_grid_size;

    // inputs parameters
    {
        // ParmParse is way of reading inputs from the inputs file
        ParmParse pp;

        // We need to get n_cell from the inputs file - this is the
        // number of cells on each side of a square (or cubic) domain.
        pp.get("n_cell", n_cell);

        // The domain is broken into boxes of size max_grid_size
        max_grid_size = 32;
        pp.query("max_grid_size", max_grid_size);

    }

    Vector<int> is_periodic(AMREX_SPACEDIM, 0);
    for (int idim=0; idim < AMREX_SPACEDIM; ++idim) {
      is_periodic[idim] = 1;
    }

    // make BoxArray and Geometry
    BoxArray ba;
    Geometry geom;
    {
        IntVect dom_lo(AMREX_D_DECL(       0,        0,        0));
        IntVect dom_hi(AMREX_D_DECL(n_cell-1, n_cell-1, n_cell-1));
        Box domain(dom_lo, dom_hi);

        // Initialize the boxarray "ba" from the single box "bx"
        ba.define(domain);

        // Break up boxarray "ba" into chunks no larger than
        // "max_grid_size" along a direction
        ba.maxSize(max_grid_size);

        // This defines the physical box, [0, 1] in each direction.
        RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                         {AMREX_D_DECL(1.0, 1.0, 1.0)});

        // This defines a Geometry object
        geom.define(domain, &real_box,
                    CoordSys::cartesian, is_periodic.data());
    }

    // Nghost = number of ghost cells for each array
    int Nghost = 0;

    // do the runtime parameter initializations and microphysics inits
    if (ParallelDescriptor::IOProcessor()) {
      std::cout << "reading extern runtime parameters ..." << std::endl;
    }

    ParmParse ppa("amr");

    init_unit_test();

    // A setter between launches must preserve what the first kernel saw.
    // Use a second parameter to check that updating the group preserves it.
    const bool use_tables = network_rp::use_tables();
    const Real small_x = network_rp::small_x();
    Gpu::DeviceVector<int> result(2);
    auto* checks = result.data();
    for (int i = 0; i < 2; ++i) {
        const bool expected = i == 0 ? !use_tables : use_tables;
        network_rp::set_use_tables(expected);
        AMREX_ALWAYS_ASSERT(network_rp::use_tables() == expected);
        ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
            checks[i] = network_rp::use_tables() == expected &&
                        network_rp::small_x() == small_x;
        });
    }
    int host_checks[2];
    Gpu::copy(Gpu::deviceToHost, result.begin(), result.end(), host_checks);
    AMREX_ALWAYS_ASSERT(host_checks[0] && host_checks[1]);

    init_unit_test_eos();

    // for C++
    plot_t vars;

    vars = init_variables();

    amrex::Vector<std::string> names;
    get_varnames(vars, names);

    // time = starting time in the simulation
    Real time = 0.0;

    // How Boxes are distributed among MPI processes
    DistributionMapping dm(ba);

    // we allocate our main multifabs
    MultiFab state(ba, dm, vars.n_plot_comps, Nghost);

    // Initialize the state to zero; we will fill
    // it in below in do_eos.
    state.setVal(0.0);

    // What time is it now?  We'll use this to compute total run time.
    Real strt_time = ParallelDescriptor::second();

    Real dlogrho = 0.0e0_rt;
    Real dlogT   = 0.0e0_rt;

    if (n_cell > 1) {
        dlogrho = (std::log10(unit_test_rp::dens_max()) - std::log10(unit_test_rp::dens_min()))/(n_cell - 1);
        dlogT   = (std::log10(unit_test_rp::temp_max()) - std::log10(unit_test_rp::temp_min()))/(n_cell - 1);
    }

    init_t comp_data = setup_composition(n_cell);

    // Initialize the state and compute the different thermodynamics
    // by inverting the EOS
    for ( MFIter mfi(state); mfi.isValid(); ++mfi )
    {
        const Box& bx = mfi.validbox();

        Array4<Real> const sp = state.array(mfi);

        eos_test_C(bx, dlogrho, dlogT, comp_data, vars, sp);

    }

    // Call the timer again and compute the maximum difference between
    // the start time and stop time over all processors
    Real stop_time = ParallelDescriptor::second() - strt_time;
    const int IOProc = ParallelDescriptor::IOProcessorNumber();
    ParallelDescriptor::ReduceRealMax(stop_time, IOProc);

    if (is_input_valid(eos_input_sh)) {
        test_eos_t<eos_extra_t> state_check;
        get_xn(0, comp_data, state_check.xn, unit_test_rp::uniform_xn());
        state_check.rho = unit_test_rp::dens_min();
        state_check.T = unit_test_rp::temp_min();
        eos(eos_input_rt, state_check);
        AMREX_ALWAYS_ASSERT(state_check.converged);

        // A fallback evaluation of rho,T must clear the previous success.
        state_check.s = -1.0_rt;
        eos(eos_input_sh, state_check);
        AMREX_ALWAYS_ASSERT(!state_check.converged);
    }

    Real tolerance = 0.0_rt;
    ParmParse("unit_test").query("inversion_tol", tolerance);
    auto check_error = [&](int n) {
        const Real error = state.norm0(n);
        Print() << names[n] << " max = " << error << "\n";
        if (tolerance > 0.0_rt && !(error <= tolerance)) {
            amrex::Abort(names[n] + " exceeded unit_test.inversion_tol");
        }
    };
    if (is_input_valid(eos_input_tg)) {
        check_error(vars.ierr_rho_eos_tg);
    }
    if (is_input_valid(eos_input_sh)) {
        check_error(vars.ierr_rho_eos_sh);
        check_error(vars.ierr_T_eos_sh);
    }

    std::string name = "test_eos.";

    // Write a plotfile
    WriteSingleLevelPlotfile(name + std::string(eos_name), state, names, geom, time, 0);

    write_job_info(name + std::string(eos_name));

    // Tell the I/O Processor to write out the "run time"
    amrex::Print() << "Run time = " << stop_time << std::endl;

}
